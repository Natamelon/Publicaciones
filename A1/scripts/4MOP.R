# 4MOP.R | A1 | MOP posterior a 3MOD, sin recalibracion.
RAIZ <- path.expand(Sys.getenv("A1_RAIZ", unset="~/Documents/Autónomo/A1"))
DIR_MOD <- path.expand(Sys.getenv("A1_MOD_SALIDA", unset=file.path(RAIZ,"MOD_55_A1")))
IDS <- c("SP001", "SP002", "SP003")
NOMBRES <- c(SP001="Cariniana pyriformis", SP002="Swietenia macrophylla",
             SP003="Cedrela odorata")
SALIDA <- file.path(RAIZ, "MOP")
N_REFERENCIA <- 10000L
PORC_VECINOS <- 1
SEMILLA <- 20261217L
CELDAS_BLOQUE <- 40000L    # Reduce si RStudio agota memoria.
RUTA_DEPTOS <- path.expand(Sys.getenv("A1_DEPARTAMENTOS_SHP",
  unset="~/Documents/Insumos/DepartamentosCO/departamentos.shp"))
SOBRESCRIBIR <- TRUE       # Solo afecta productos de la carpeta MOP.
PKG <- c("terra", "sf", "rnaturalearth", "rnaturalearthdata", "RANN",
         "mop", "openxlsx")
faltan <- PKG[!vapply(PKG, requireNamespace, logical(1), quietly=TRUE)]
if (length(faltan)) stop("Instala primero: install.packages(c(",
  paste(sprintf('"%s"', faltan),collapse=", "), "))", call.=FALSE)
dir.create(SALIDA, recursive=TRUE, showWarnings=FALSE)
terra::terraOptions(memfrac=0.20, memmax=1.5, todisk=TRUE, progress=1)
WOPT <- list(gdal=c("COMPRESS=LZW","TILED=YES"), datatype="FLT4S")
WOPT_BIN <- list(gdal=c("COMPRESS=LZW","TILED=YES"), datatype="INT1U",
                 NAflag=255)
check <- function(ok, ...) if (!isTRUE(ok)) stop(..., call.=FALSE)
logg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")
check(dir.exists(DIR_MOD), "No existe carpeta de 3MOD: ", DIR_MOD)
check(N_REFERENCIA >= 100L && PORC_VECINOS > 0 && PORC_VECINOS <= 100,
      "Parametros de referencia invalidos")
col0 <- sf::st_transform(sf::st_make_valid(
  rnaturalearth::ne_countries(country="Colombia", scale=10, returnclass="sf")),4326)
pol <- suppressWarnings(sf::st_cast(sf::st_geometry(col0), "POLYGON"))
check(length(pol)>0L,"No se encontro Colombia continental")
ii <- which.max(as.numeric(sf::st_area(sf::st_transform(pol,6933))))
colombia <- terra::vect(sf::st_sf(geometry=pol[ii]))
deptos <- if (file.exists(RUTA_DEPTOS)) terra::vect(RUTA_DEPTOS) else NULL
if (!is.null(deptos)) {
  if (!terra::same.crs(deptos,colombia))
    deptos <- terra::project(deptos,terra::crs(colombia))
  deptos <- terra::crop(deptos,terra::ext(colombia))
}
leer_pca <- function(obj, id) {
  p <- obj$pca
  vars <- as.character(p$variables_originales)
  k <- as.integer(p$n_componentes)
  check(length(k)==1L && is.finite(k) && k>=1L && length(vars)>=k,
        id, ": PCA guardado incompleto")
  check(all(vars %in% names(p$center)) && all(vars %in% names(p$scale)) &&
          all(vars %in% rownames(p$rotation)) && ncol(p$rotation)>=k,
        id, ": nombres/cargas del PCA incompatibles")
  mu <- as.numeric(p$center[vars]); sig <- as.numeric(p$scale[vars])
  rot <- as.matrix(p$rotation[vars,seq_len(k),drop=FALSE])
  check(all(is.finite(c(mu,sig,rot))) && all(sig>0), id, ": PCA invalido")
  nombres <- paste0("PC",seq_len(k))
  if (!is.null(obj$variables_modelo))
    check(identical(as.character(obj$variables_modelo),nombres),
          id, ": el orden PCA no coincide con las variables del modelo")
  list(vars=vars,k=k,mu=mu,sig=sig,rot=rot,nombres=nombres)
}
crear_pc <- function(bio, p, destino) {
  b <- bio[[p$vars]]
  fun <- function(v) {
    es_vector <- is.null(dim(v))
    if (es_vector) v <- matrix(v,nrow=1)
    out <- matrix(NA_real_, nrow(v), p$k)
    ok <- rowSums(!is.finite(v))==0L
    if (any(ok)) {
      z <- sweep(v[ok,,drop=FALSE],2,p$mu,"-")
      z <- sweep(z,2,p$sig,"/")
      out[ok,] <- z %*% p$rot
    }
    if (es_vector) as.numeric(out[1,]) else out
  }
  r <- terra::app(b,fun,filename=destino,overwrite=TRUE,wopt=WOPT)
  check(terra::nlyr(r)==p$k,"Numero de capas PC reconstruidas incorrecto")
  names(r) <- p$nombres
  r
}
referencia_M <- function(pc, seed) {
  set.seed(seed)
  k <- terra::nlyr(pc)
  mi <- rep(Inf,k); ma <- rep(-Inf,k)
  n_validas <- 0
  ref <- matrix(numeric(),nrow=0,ncol=k)
  claves <- numeric(); celdas <- numeric()
  nr <- max(1L,floor(CELDAS_BLOQUE/terra::ncol(pc)))
  terra::readStart(pc)
  on.exit(terra::readStop(pc),add=TRUE)
  for (r in seq.int(1L,terra::nrow(pc),by=nr)) {
    n <- min(nr,terra::nrow(pc)-r+1L)
    v <- terra::readValues(pc,row=r,nrows=n,mat=TRUE)
    i <- which(rowSums(!is.finite(v))==0L)
    if (!length(i)) next
    x <- v[i,,drop=FALSE]
    n_validas <- n_validas+nrow(x)
    mi <- pmin(mi,apply(x,2,min))
    ma <- pmax(ma,apply(x,2,max))
    u <- runif(nrow(x))
    j <- if (length(claves)<N_REFERENCIA) seq_along(u) else which(u<max(claves))
    if (!length(j)) next
    ref <- rbind(ref,x[j,,drop=FALSE])
    claves <- c(claves,u[j])
    celdas <- c(celdas,(r-1)*terra::ncol(pc)+i[j])
    if (length(claves)>N_REFERENCIA) {
      sel <- order(claves)[seq_len(N_REFERENCIA)]
      ref <- ref[sel,,drop=FALSE]; claves <- claves[sel]; celdas <- celdas[sel]
    }
  }
  check(n_validas>=100 && nrow(ref)==min(n_validas,N_REFERENCIA) &&
          all(is.finite(c(mi,ma))),"M sin suficientes celdas completas")
  colnames(ref) <- names(pc)
  names(mi) <- names(ma) <- names(pc)
  o <- order(celdas)
  list(datos=ref[o,,drop=FALSE],celdas=celdas[o],min=mi,max=ma,
       n_validas=n_validas,seed=seed)
}
distancia_vecinos <- function(ref,x,k) {
  if (!nrow(x)) return(numeric())
  d <- RANN::nn2(data=ref,query=x,k=k,eps=0,
                 treetype="kd",searchtype="standard")$nn.dists
  rowMeans(d)
}
auditar_motor <- function(ref,k) {
  q <- ref[seq_len(min(60L,nrow(ref))),,drop=FALSE]
  a <- distancia_vecinos(ref,q,k)
  b <- mop::mop_distance(m_matrix=ref,g_matrix=q,distance="euclidean",
                         percentage=PORC_VECINOS,comp_each=10,
                         parallel=FALSE,progress_bar=FALSE)
  check(length(a)==length(b) && all(is.finite(c(a,b))),
        "Error al comprobar mop::mop_distance")
  error <- max(abs(a-b))
  check(error<1e-6,"RANN no coincide con mop::mop_distance; error maximo: ",error)
  error
}
proyectar_mop <- function(pc_g,pred,ref,k,destino) {
  check(terra::compareGeom(pc_g,pred,stopOnError=FALSE),"Grillas G incompatibles")
  pc_pred <- c(pc_g,pred)
  res <- terra::rast(pred,nlyrs=2)
  names(res) <- c("distancia_mop","extrapolacion_estricta")
  terra::readStart(pc_pred)
  on.exit(terra::readStop(pc_pred),add=TRUE)
  invisible(terra::writeStart(res,filename=destino,overwrite=TRUE,wopt=WOPT))
  abierto <- TRUE
  on.exit(if (abierto) try(terra::writeStop(res),silent=TRUE),add=TRUE)
  nr <- max(1L,floor(CELDAS_BLOQUE/terra::ncol(pred)))
  filas <- seq.int(1L,terra::nrow(pred),by=nr)
  n_validas <- n_estrictas <- 0
  for (j in seq_along(filas)) {
    r <- filas[j]; n <- min(nr,terra::nrow(pred)-r+1L)
    a <- terra::readValues(pc_pred,row=r,nrows=n,mat=TRUE)
    x <- a[,seq_len(terra::nlyr(pc_g)),drop=FALSE]
    colnames(x) <- colnames(ref$datos)
    ok <- is.finite(a[,ncol(a)])
    check(!any(ok & rowSums(!is.finite(x))>0L),
          "Hay predicciones validas sin PC completas: revisar BIO/PCA")
    out <- matrix(NA_real_,nrow(a),2)
    if (any(ok)) {
      y <- x[ok,,drop=FALSE]
      fuera <- rowSums(sweep(y,2,ref$min,"<") |
                           sweep(y,2,ref$max,">"))>0L
      out[ok,2] <- as.integer(fuera)
      n_validas <- n_validas+length(fuera)
      n_estrictas <- n_estrictas+sum(fuera)
      if (any(!fuera)) {
        ds <- distancia_vecinos(ref$datos,y[!fuera,,drop=FALSE],k)
        check(all(is.finite(ds) & ds>=0),"Distancias MOP invalidas")
        out[which(ok)[!fuera],1] <- ds
      }
    }
    terra::writeValues(res,as.numeric(out),r,n)
  }
  res <- terra::writeStop(res)
  abierto <- FALSE
  check(n_validas>0,"G sin celdas validas")
  list(raster=res,n_validas=n_validas,n_estrictas=n_estrictas)
}
obtener_t10 <- function(obj,dir_mod) {
  f <- file.path(dir_mod,"RESUMEN_MOD.xlsx")
  t_rds <- suppressWarnings(as.numeric(obj$t10_seleccionado))
  if (length(t_rds)!=1L || !is.finite(t_rds) || t_rds<=0 || t_rds>=1)
    t_rds <- NA_real_
  if (file.exists(f)) {
    d <- tryCatch(openxlsx::read.xlsx(f,sheet="MODELOS"),error=function(e) NULL)
    if (!is.null(d) && "SELECCION" %in% names(d)) {
      ix <- which(grepl("^SELECCIONADO",as.character(d$SELECCION)))
      campo <- intersect(c("T10","THR_OM10_CANDIDATO"),names(d))
      if (length(ix)==1L && length(campo)) {
        t <- suppressWarnings(as.numeric(d[[campo[1]]][ix]))
        if (is.finite(t) && t>0 && t<1) {
          if (is.finite(t_rds) && abs(t-t_rds)>1e-6)
            warning("T10 Excel y RDS difieren: se usa el Excel, como MACRO. Verificar que el TIFF sea el definitivo.")
          return(list(valor=t,fuente=paste("Excel MODELOS:",campo[1])))
        }
      }
      warning("No se identifico T10 unico en Excel; se consulta RDS.")
    }
  }
  list(valor=t_rds,fuente=if(is.finite(t_rds)) "RDS" else "No disponible")
}
sumar <- function(r) as.numeric(terra::global(r,"sum",na.rm=TRUE)[1,1])
porc <- function(x,den) if (is.finite(den) && den>0) 100*x/den else NA_real_
area_en <- function(area,cond) sumar(terra::ifel(cond,area,0))
gmax <- function(r) suppressWarnings(as.numeric(terra::global(r,"max",na.rm=TRUE)[1,1]))
ejecutar <- function(id,numero) {
  logg("INICIO",id,NOMBRES[id])
  dir_mod <- file.path(DIR_MOD,id)
  dir_co <- file.path(dir_mod,"03_RASTER_PREDICCIONES","COLOMBIA")
  ruta_rds <- file.path(dir_mod,"01_MODELOS",paste0(id,"_MOD.rds"))
  ruta_pred <- file.path(dir_co,paste0(id,"_COLOMBIA_cloglog.tif"))
  check(file.exists(ruta_rds),"Falta RDS: ",ruta_rds)
  check(file.exists(ruta_pred),"Falta prediccion definitiva: ",ruta_pred)
  obj <- readRDS(ruta_rds)
  if (!is.null(obj$ID_ESPECIE))
    check(identical(as.character(obj$ID_ESPECIE),id),"RDS de otra especie")
  p <- leer_pca(obj,id)
  rutas_bio <- as.character(obj$rutas$bio)
  ruta_m <- as.character(obj$rutas$gpkg_m)
  check(length(rutas_bio)==19L && all(file.exists(rutas_bio)),
        "Faltan BIO originales guardadas en RDS: ",id)
  check(length(ruta_m)==1L && file.exists(ruta_m),"Falta GPKG M: ",id)
  bio <- terra::rast(rutas_bio)
  names(bio) <- paste0("BIO",1:19)
  m <- terra::vect(ruta_m)
  check(nrow(m)>0L,"Area M vacia: ",id)
  check(terra::same.crs(bio,m),"CRS de M no coincide con BIO: ",id)
  pred0 <- terra::rast(ruta_pred)
  check(terra::nlyr(pred0)==1L && terra::same.crs(pred0,bio),
        "Prediccion definitiva incompatible con BIO")
  t10 <- obtener_t10(obj,dir_mod)
  out <- file.path(SALIDA,id)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  estado <- file.path(out,"ESTADO.txt")
  writeLines("EN PROCESO",estado)
  tmp <- tempfile(paste0("MOP_",id,"_"))
  dir.create(tmp)
  on.exit({invisible(gc());unlink(tmp,recursive=TRUE,force=TRUE)},add=TRUE)
  col_g <- if (terra::same.crs(colombia,pred0)) colombia else
    terra::project(colombia,terra::crs(pred0))
  pred <- terra::mask(pred0,col_g,filename=file.path(tmp,"pred_mascara.tif"),
                      overwrite=TRUE,wopt=WOPT)
  logg(id,"reconstruyendo PC en M")
  bio_m <- terra::crop(bio[[p$vars]],m,snap="near")
  pc_m0 <- crear_pc(bio_m,p,file.path(tmp,"pc_m.tif"))
  pc_m <- terra::mask(pc_m0,m,filename=file.path(tmp,"pc_m_mask.tif"),
                      overwrite=TRUE,wopt=WOPT)
  names(pc_m) <- p$nombres
  ref <- referencia_M(pc_m,SEMILLA+numero)
  k <- max(1L,ceiling(nrow(ref$datos)*PORC_VECINOS/100))
  error <- auditar_motor(ref$datos,k)
  logg(id,"M:",ref$n_validas,"celdas; muestra:",nrow(ref$datos),
       "; vecinos:",k,"; error control:",format(error,scientific=TRUE))
  ref$xy <- terra::xyFromCell(pc_m,ref$celdas)
  ref$k_vecinos <- k
  ref$porcentaje <- PORC_VECINOS
  ref$variables <- p$nombres
  ref$pca <- p
  saveRDS(ref,file.path(out,paste0(id,"_REFERENCIA_M.rds")),compress="gzip")
  rangos <- data.frame(PC=p$nombres,MIN_M=ref$min,MAX_M=ref$max,
                       row.names=NULL)
  utils::write.csv(rangos,file.path(out,paste0(id,"_RANGOS_PC_M.csv")),
                   row.names=FALSE,fileEncoding="UTF-8")
  logg(id,"reconstruyendo PC en Colombia")
  bio_g <- terra::crop(bio[[p$vars]],terra::ext(pred),snap="near")
  check(terra::compareGeom(bio_g[[1]],pred,stopOnError=FALSE),
        "La grilla de BIO G no coincide con el TIFF: NO se remuestrea")
  pc_g <- crear_pc(bio_g,p,file.path(tmp,"pc_g.tif"))
  dg <- proyectar_mop(pc_g,pred,ref,k,file.path(tmp,"mop_dos_bandas.tif"))
  dist <- dg$raster[[1]]
  strict <- dg$raster[[2]]
  names(dist) <- "distancia_mop"
  names(strict) <- "extrapolacion_estricta"
  ruta_dist <- file.path(out,paste0(id,"_MOP_DISTANCIA.tif"))
  ruta_strict <- file.path(out,paste0(id,"_MOP_ESTRICTO.tif"))
  ruta_sim <- file.path(out,paste0(id,"_MOP_SIMILITUD.tif"))
  dist <- terra::writeRaster(dist,ruta_dist,overwrite=SOBRESCRIBIR,wopt=WOPT)
  strict <- terra::writeRaster(strict,ruta_strict,overwrite=SOBRESCRIBIR,wopt=WOPT_BIN)
  dmax <- if (dg$n_validas>dg$n_estrictas) gmax(dist) else NA_real_
  if (is.finite(dmax) && dmax>0) {
    sim <- terra::ifel(strict==1,0,1-dist/(1.05*dmax))
  } else {
    sim <- terra::ifel(strict==1,0,1)
  }
  names(sim) <- "similitud_mop"
  sim <- terra::writeRaster(sim,ruta_sim,overwrite=SOBRESCRIBIR,wopt=WOPT)
  area <- terra::cellSize(pred,unit="km",mask=TRUE,
                          filename=file.path(tmp,"area_km2.tif"),overwrite=TRUE)
  total_km2 <- sumar(area)
  estricto_km2 <- area_en(area,strict==1)
  check(abs(sumar(strict)-dg$n_estrictas)<0.5,
        "Conteo de celdas estrictas inconsistente")
  check(abs(sumar(!is.na(strict))-dg$n_validas)<0.5,
        "Conteo de celdas evaluadas inconsistente")
  a_idon <- a_idon_ex <- a_coinc <- a_coinc_ex <- NA_real_
  if (is.finite(t10$valor)) {
    idon <- pred>=t10$valor
    a_idon <- area_en(area,idon)
    a_idon_ex <- area_en(area,idon & strict==1)
    ruta_upra <- file.path(dir_co,paste0(id,"_UPRA_A1_A2_A3.tif"))
    if (file.exists(ruta_upra)) {
      upra <- terra::rast(ruta_upra)
      if (terra::compareGeom(upra,pred,stopOnError=FALSE)) {
        apta <- terra::ifel(is.na(upra),FALSE,upra==1 | upra==2 | upra==3)
        coinc <- idon & apta
        a_coinc <- area_en(area,coinc)
        a_coinc_ex <- area_en(area,coinc & strict==1)
      } else warning(id,": raster UPRA no alineado; se omite auditoria UPRA.")
    }
  }
  antigua <- file.path(dir_mod,"04_DIAGNOSTICO_MOP",
                        paste0(id,"_COLOMBIA_MOP_BASICO.tif"))
  n_dif <- n_comunes <- NA_real_
  if (file.exists(antigua)) {
    ant <- terra::rast(antigua)
    if (terra::compareGeom(ant,strict,stopOnError=FALSE)) {
      comunes <- !is.na(ant) & !is.na(strict)
      n_comunes <- sumar(comunes)
      n_dif <- sumar(terra::ifel(comunes,ant!=strict,0))
      if (n_dif>0) warning(id,": ",n_dif,
        " celdas difieren del diagnostico anterior; revisar rangos y mascara.")
    }
  }
  resumen <- data.frame(
    ID=id,ESPECIE=unname(NOMBRES[id]),N_PC=p$k,
    N_CELDAS_VALIDAS_M=ref$n_validas,N_MUESTRA_M=nrow(ref$datos),
    PORC_VECINOS=PORC_VECINOS,K_VECINOS=k,SEMILLA=ref$seed,
    ERROR_CONTROL_MOP=error,N_CELDAS_VALIDAS_G=dg$n_validas,
    N_CELDAS_ESTRICTAS=dg$n_estrictas,
    PORC_CELDAS_ESTRICTAS=porc(dg$n_estrictas,dg$n_validas),
    AREA_G_KM2=total_km2,AREA_ESTRICTA_KM2=estricto_km2,
    PORC_AREA_G_ESTRICTA=porc(estricto_km2,total_km2),
    DISTANCIA_MAX_NO_ESTRICTA=dmax,T10=t10$valor,FUENTE_T10=t10$fuente,
    AREA_IDONEA_KM2=a_idon,AREA_IDONEA_ESTRICTA_KM2=a_idon_ex,
    PORC_AREA_IDONEA_ESTRICTA=porc(a_idon_ex,a_idon),
    AREA_COINCIDENTE_KM2=a_coinc,AREA_COINCIDENTE_ESTRICTA_KM2=a_coinc_ex,
    PORC_AREA_COINCIDENTE_ESTRICTA=porc(a_coinc_ex,a_coinc),
    N_COMUNES_CON_MOP_ANTERIOR=n_comunes,N_DIF_CON_MOP_ANTERIOR=n_dif,
    RUTA_M=ruta_m,RUTA_RDS=ruta_rds,RUTA_PREDICCION=ruta_pred,
    RUTA_SIMILITUD=ruta_sim,RUTA_DISTANCIA=ruta_dist,RUTA_ESTRICTO=ruta_strict)
  utils::write.csv(resumen,file.path(out,paste0(id,"_RESUMEN_MOP.csv")),
                   row.names=FALSE,fileEncoding="UTF-8")
  writeLines(c("COMPLETADO",paste("Fecha:",Sys.time()),
    paste("Referencia:",ref$n_validas,"celdas validas de M"),
    paste("Extrapolacion estricta respecto al area G evaluada:",
          round(resumen$PORC_AREA_G_ESTRICTA,3),"%")),estado)
  logg(id,"COMPLETADO. Area G con extrapolacion estricta:",
       round(resumen$PORC_AREA_G_ESTRICTA,3),"%")
  resumen
}
figura <- function(tab) {
  archivo <- file.path(SALIDA,"FIGURA_SUPLEMENTARIA_MOP.png")
  pal <- grDevices::colorRampPalette(c("#E6F1F7","#82B8C8","#3D8797",
                                     "#125366","#083A4B"))(100)
  grDevices::png(archivo,width=3600,height=2150,res=300)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(1,2,3,4,4,4),nrow=2,byrow=TRUE),
                   heights=c(7.2,0.8))
  for (i in seq_len(nrow(tab))) {
    sim <- terra::rast(tab$RUTA_SIMILITUD[i])
    est <- terra::rast(tab$RUTA_ESTRICTO[i])
    cont <- terra::ifel(est==0,sim,NA)
    graphics::par(mar=c(1.1,0.7,2.0,0.7),xaxs="i",yaxs="i")
    if (tab$N_CELDAS_ESTRICTAS[i]<tab$N_CELDAS_VALIDAS_G[i]) {
      terra::plot(cont,col=pal,type="continuous",range=c(0,1),
                  legend=FALSE,axes=FALSE,box=FALSE,main="",
                  mar=c(1.1,0.7,2.0,0.7),maxcell=terra::ncell(cont))
    } else {
      terra::plot(colombia,col=NA,border="#222222",axes=FALSE,main="")
    }
    if (tab$N_CELDAS_ESTRICTAS[i]>0) {
      e <- terra::ifel(est==1,1,NA)
      terra::plot(e,col="#D73027",legend=FALSE,add=TRUE,
                  maxcell=terra::ncell(e))
    }
    if (!is.null(deptos)) terra::plot(deptos,add=TRUE,col=NA,border="#C2C0BC",lwd=.35)
    terra::plot(colombia,add=TRUE,col=NA,border="#222222",lwd=.75)
    graphics::title(main=bquote(.(paste0(letters[i],") "))~
                                 italic(.(tab$ESPECIE[i]))),cex.main=1.05)
  }
  graphics::par(mar=c(0,0,0,0))
  graphics::plot.new(); graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
  xx <- seq(.16,.64,length.out=101)
  for (i in 1:100) graphics::rect(xx[i],.45,xx[i+1],.67,
                                      col=pal[i],border=NA)
  graphics::text(c(.16,.40,.64),.32,labels=c("0","0.5","1"),cex=.85)
  graphics::text(.40,.84,"Similitud ambiental relativa",cex=.95)
  graphics::rect(.72,.45,.75,.67,col="#D73027",border=NA)
  graphics::text(.765,.56,"Extrapolación estricta",pos=4,cex=.9)
  invisible(archivo)
}
logg("Inicio MOP A1. NO se modificaran los modelos, PCA ni T10.")
resultados <- vector("list",length(IDS))
for (i in seq_along(IDS)) {
  resultados[[i]] <- ejecutar(IDS[i],i)
  invisible(gc())
}
tabla <- do.call(rbind,resultados)
utils::write.csv(tabla,file.path(SALIDA,"RESUMEN_MOP.csv"),
                 row.names=FALSE,fileEncoding="UTF-8")
openxlsx::write.xlsx(list(MOP=tabla),file.path(SALIDA,"RESUMEN_MOP.xlsx"),
                     overwrite=SOBRESCRIBIR)
figura(tabla)
writeLines(capture.output(sessionInfo()),file.path(SALIDA,"SESSION_INFO.txt"))
writeLines(c(
 "M = CN10 terrestre original; G = celdas validas de prediccion Colombia continental.",
 "Extrapolacion estricta: al menos una PC fuera del minimo-maximo de M (todas las celdas completas).",
 "Distancia MOP: media euclidiana al 1% mas cercano de una muestra aleatoria reproducible de hasta 10000 celdas de M.",
 "La distancia es mayor donde hay menor similitud; es NA en extrapolacion estricta y fuera de G.",
 "Similitud: cero en extrapolacion estricta; para el resto 1 - distancia/(1.05 * max distancia no estricta).",
 "Similitud relativa POR ESPECIE, no probabilidad ni escala absoluta comparable entre especies.",
 "Los porcentajes AREA se ponderan por superficie de celdas (km2); el denominador G excluye NA.",
 "PORC_AREA_IDONEA_ESTRICTA: denominador superficie idonea por T10 original, si disponible.",
 "PORC_AREA_COINCIDENTE_ESTRICTA: denominador superficie de coincidencia modelada con UPRA A1-A3, si disponible.",
 "No se aplica una mascara MOP a las predicciones ni se recalcula la coincidencia publicada.",
 "Owens et al. (2013): https://doi.org/10.1016/j.ecolmodel.2013.04.011",
 "Cobos et al. (2024): https://doi.org/10.21425/fob.17.132916",
 "El calculo de vecinos exactos con RANN se comprueba contra mop::mop_distance."
 ),file.path(SALIDA,"LEEME.txt"),useBytes=TRUE)
print(tabla[,c("ESPECIE","PORC_AREA_G_ESTRICTA","PORC_AREA_IDONEA_ESTRICTA",
               "PORC_AREA_COINCIDENTE_ESTRICTA")],row.names=FALSE)
logg("MOP A1 finalizado. Productos en:",SALIDA)
