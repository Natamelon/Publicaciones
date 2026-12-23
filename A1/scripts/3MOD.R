# 3MOD.R | A1 | SDM y coincidencia cacaotera | R2, 2026-12-22
# PCA único de presencias, MaxEnt/maxnet, 55 configuraciones y 4 bloques.
# MOP estricto es un diagnóstico de rangos; el MOP completo de S1 se calcula aparte.
# AICc SWD (fondo muestreado); evaluación espacial con PCA previo a las particiones.
options(timeout = 900)
REQ <- c("terra", "sf", "ENMeval", "maxnet", "rnaturalearth", "rnaturalearthdata", "openxlsx", "lwgeom")
faltan <- REQ[!vapply(REQ, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Instalar antes: ", paste(faltan, collapse = ", "), call.=FALSE)
invisible(lapply(REQ, library, character.only=TRUE))
terra::terraOptions(memfrac=.20, memmax=1.5, todisk=TRUE, threads=1, progress=1)
sf::sf_use_s2(FALSE)
# Configuración ----
RAIZ <- path.expand(Sys.getenv("A1_RAIZ", unset="~/Documents/Autónomo/A1"))
PREVUELO <- Sys.getenv("A1_PREVUELO", unset="0") == "1"
SOLO_MACRO_FINAL <- Sys.getenv("A1_MOD_SOLO_MACRO", unset="0") == "1"
# La corrida completa no sobrescribe el directorio histórico MOD.
DIR_MOD <- path.expand(Sys.getenv("A1_MOD_SALIDA", unset=file.path(RAIZ,
  if (SOLO_MACRO_FINAL) "MOD" else "MOD_55_A1")))
DIR_FINAL <- file.path(DIR_MOD, if (SOLO_MACRO_FINAL) "FIGURA_COINCIDENCIA_VERDE_A1_DEPTOS" else "FIGURA_COINCIDENCIA_VERDE")
UPRA_SHP <- path.expand(Sys.getenv("A1_UPRA_SHP", unset="~/Documents/Insumos/areasaptascacao/Aptitud_Cacao_Dic2019.shp"))
RUTA_DEPARTAMENTOS <- path.expand(Sys.getenv("A1_DEPARTAMENTOS_SHP", unset="~/Documents/Insumos/DepartamentosCO/departamentos.shp"))
# Conservar los 55 T10, métricas y modelos; PNG de candidatos opcionales.
MAPAS_CANDIDATOS <- Sys.getenv("A1_MAPAS_CANDIDATOS", unset="0") == "1"
ESPECIES_MACRO <- c("SP001","SP002","SP003")
NOMBRES_ESPECIES <- c(SP001="Cariniana pyriformis", SP002="Swietenia macrophylla", SP003="Cedrela odorata")
# Referencias históricas del ODMAP consolidado: selección, métricas y superficies.
REF <- data.frame(ID=ESPECIES_MACRO, N_M=c(198L,1586L,9963L), N_PRES=c(143L,684L,3107L),
  FC=c("LQH","LQ","LQ"), RM=c(10,8,7), INDICE=c(54L,42L,37L),
  AUC=c(.722934664970087,.666386444040982,.709205739825655),
  AUCE=c(.795847516099359,.79055512267267,.73993827518194),
  OR10=c(.132936507936508,.152046783625731,.318295237431835),
  AICc=c(2509.09538699895,12102.2787991448,57605.4699131794),
  DELTA=c(74.9205830729657,667.271889787735,786.392020416839),
  NCOEF=c(6L,9L,7L), T10=c(.415585803246461,.406367023484004,.582679795454801),
  IDONEA_KM2=c(537824.851929701,598256.613591546,978769.50490664),
  UPRA_KM2=167088.240127431, COINC_KM2=c(82347.3941339299,85254.6798993315,165087.549113715))
SEED <- 20261026L
MIN_PRESENCIAS <- 20L
N_BACKGROUND <- 10000L
MAX_INTENTOS_BG <- 8L
N_LOTE_BG <- 25000L
MAX_CELDAS_VALIDAS <- 30000000
FC <- c("L","LQ","H","LQH","LQHP")
RM <- c(.5,1:10)
PCA_VAR_EXPLICADA <- .95
BLOCK_K <- 4L
BLOCK_MIN_PRES_TEST <- 2L
BLOCK_MIN_BG_TEST <- 20L
check <- function(ok, ...) if (!isTRUE(ok)) stop(paste0(...),call.=FALSE)
leer_csv <- function(f) utils::read.csv(f,colClasses="character",check.names=FALSE,
  fileEncoding="UTF-8",na.strings=c("","NA"),stringsAsFactors=FALSE)

# Contrato de 2M y trazabilidad con 1GBIF ----
DM <- file.path(RAIZ,"M","02_DIAGNOSTICOS")
ENTRADA <- file.path(DM,"ENTRADA_PARA_MOD.csv")
DECISIONES <- file.path(DM,"DECISION_POR_OCURRENCIA.csv")
validar_m <- function() {
  estado <- readLines(file.path(RAIZ,"M","ESTADO_M.txt"),warn=FALSE)
  check(length(estado)>0 && estado[1]=="CN10_TERRESTRE_Y_CONTRATO_MOD_GENERADOS" &&
    "Referencias históricas ODMAP: TRUE" %in% estado,"2M no validado")
  gb <- readLines(file.path(RAIZ,"GBIF","03_AUDITORIA","ESTADO_GBIF.txt"),warn=FALSE)
  limpio <- file.path(RAIZ,"GBIF","04_LIMPIO","LIMPIO.csv")
  h <- unname(tools::md5sum(limpio))
  check(!is.na(h) && gb[1]=="VALIDADO_SEGUN_REGLAS_AUTOMATIZADAS" &&
    paste("LIMPIO CSV MD5",h) %in% gb && paste("MD5 LIMPIO:",h) %in% estado,
    "LIMPIO.csv no corresponde a GBIF y M validados")
  m <- leer_csv(ENTRADA); d <- leer_csv(DECISIONES)
  cm <- c("ID_ESPECIE","ESPECIE","M_OPERATIVA","GPKG_CN10","GPKG_CN10_TERRESTRE",
    "N_CANDIDATAS_MOD","LIMPIO_CSV_MD5",paste0("RUTA_BIO",1:19))
  cd <- c("ID_ESPECIE","ESPECIE","ID_REGISTRO","LONGITUD","LATITUD",
    "APTO_CALIBRACION_BIO19_CN10_TERRESTRE","DENTRO_CN10_TERRESTRE","EN_TIERRA_NE10",
    "N_BIO_DISPONIBLES","LIMPIO_CSV_MD5")
  check(all(cm %in% names(m)) && all(cd %in% names(d)),"Columnas de 2M incompletas")
  check(identical(m$ID_ESPECIE,ESPECIES_MACRO) && all(m$M_OPERATIVA=="CN10_TERRESTRE") &&
    setequal(d$ID_ESPECIE,ESPECIES_MACRO) && !anyDuplicated(d$ID_REGISTRO) &&
    all(m$LIMPIO_CSV_MD5==h) && all(d$LIMPIO_CSV_MD5==h),"Contrato de M inconsistente")
  apta <- d$APTO_CALIBRACION_BIO19_CN10_TERRESTRE=="TRUE"
  crit <- d$DENTRO_CN10_TERRESTRE=="TRUE" & d$EN_TIERRA_NE10=="TRUE" & d$N_BIO_DISPONIBLES=="19"
  check(all(apta==crit) && nrow(d)==11769L &&
    identical(as.integer(table(factor(d$ID_ESPECIE[apta],levels=ESPECIES_MACRO))),REF$N_M) &&
    identical(as.integer(m$N_CANDIDATAS_MOD),REF$N_M),"No coinciden decisiones o candidatos históricos")
  check(all(file.exists(c(m$GPKG_CN10,m$GPKG_CN10_TERRESTRE,unlist(m[paste0("RUTA_BIO",1:19)])))),
    "Falta una geometría o un BIO del manifiesto")
  list(m=m,d=d,h=h)
}

# Selección histórica: no sustituir candidatos ni forzar una diferencia real.
validar_elegido <- function(id, tabla, j, t10=NULL) {
  ref <- REF[match(id,REF$ID),,drop=FALSE]
  check(toupper(as.character(tabla$fc[j]))==ref$FC && as.numeric(tabla$rm[j])==ref$RM &&
    j==ref$INDICE,paste(id,"FC/RM/índice distinto del histórico"))
  columnas <- c("auc.val.avg","auc.train","or.10p.avg","AICc","DELTA_AICc","ncoef")
  # Algunas tablas históricas usan delta.AICc en vez de DELTA_AICc.
  if (!"DELTA_AICc" %in% names(tabla) && "delta.AICc" %in% names(tabla)) tabla$DELTA_AICc <- tabla$delta.AICc
  check(all(columnas %in% names(tabla)),paste(id,"faltan métricas históricas"))
  v <- as.numeric(unlist(tabla[j,columnas,drop=FALSE],use.names=FALSE))
  esperado <- as.numeric(unlist(ref[c("AUC","AUCE","OR10","AICc","DELTA","NCOEF")],use.names=FALSE))
  check(all(is.finite(v)) && all(abs(v-esperado)<=c(1e-8,1e-8,1e-8,1e-5,1e-5,0)),
    paste(id,"métricas distintas del ODMAP; revisar:",paste(signif(v-esperado,5),collapse=", ")))
  if (!is.null(t10)) check(is.finite(t10) && abs(t10-ref$T10)<=1e-8,paste(id,"T10 diferente del histórico"))
  invisible(TRUE)
}
validar_salida <- function(out)
  check(!dir.exists(out) || !length(list.files(out,all.files=TRUE,no..=TRUE)),
    "Salida ya existente: ",out,"; indique A1_MOD_SALIDA nuevo o use modo macro")

# Calibración por especie ----
ejecutar_especie <- function(ESPECIE_OBJETIVO) {
OUT <- file.path(DIR_MOD, ESPECIE_OBJETIVO)
# Evitar mezclar productos de distintas corridas. La ruta debe estar vacía.
validar_salida(OUT)
DIR_RDS <- file.path(OUT, "01_MODELOS")
DIR_MAP <- file.path(OUT, "02_MAPAS")
DIR_MAP_CAND <- file.path(DIR_MAP, "CANDIDATOS")
DIR_PRED <- file.path(OUT, "03_RASTER_PREDICCIONES")
DIR_PC <- file.path(DIR_PRED, "COMPONENTES_PCA")
DIR_CO <- file.path(DIR_PRED, "COLOMBIA")
DIR_MOP <- file.path(OUT, "04_DIAGNOSTICO_MOP")
for (d in c(OUT, DIR_RDS, DIR_MAP, DIR_PRED, DIR_PC, DIR_CO, DIR_MOP)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_MAP_CAND, recursive=TRUE, showWarnings=FALSE)
LOG <- file.path(OUT, "EJECUCION_MOD.txt")
ESTADO <- file.path(OUT, "ESTADO_MOD.txt")
RESUMEN_XLSX <- file.path(OUT, "RESUMEN_MOD.xlsx")
PCA_XLSX <- file.path(OUT, "PCA_COMPONENTES.xlsx")
BLOQUES_XLSX <- file.path(OUT, "PARTICIONES_MUSCARELLA.xlsx")
AUD <- new.env(parent=emptyenv())
escribir_excel <- function(ruta, hojas) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(hojas)) {
    openxlsx::addWorksheet(wb,nm)
    openxlsx::writeData(wb,nm,hojas[[nm]])
    openxlsx::freezePane(wb,nm,firstRow=TRUE)
  }
  openxlsx::saveWorkbook(wb,ruta,overwrite=TRUE)
  check(file.exists(ruta) && file.info(ruta)$size > 0, paste("Excel no generado:",ruta))
  ruta
}
writeLines(c("3MOD.R R2",paste("Inicio:",Sys.time()),capture.output(sessionInfo())),LOG)
writeLines("MOD_EN_PROCESO_NO_VALIDADO",ESTADO)
logg <- function(...) { x <- paste0(...,collapse=""); message(x); cat(x,"\n",file=LOG,append=TRUE) }
manifest <- CONTRATO$m[CONTRATO$m$ID_ESPECIE==ESPECIE_OBJETIVO,,drop=FALSE]
dec <- CONTRATO$d
set.seed(SEED)

numeric_coords <- function(df) {
  x <- suppressWarnings(as.numeric(df$LONGITUD))
  y <- suppressWarnings(as.numeric(df$LATITUD))
  check(all(is.finite(x) & is.finite(y)), "Coordenadas invalidas")
  cbind(lon = x, lat = y)
}

extract_vals <- function(r, xy) {
  pts <- terra::vect(data.frame(lon = xy[, 1], lat = xy[, 2]), geom = c("lon", "lat"), crs = "EPSG:4326")
  terra::extract(r, pts, ID = FALSE)
}

# Muestreo exclusivo en M ----
sample_background <- function(mask1, occ_cells, n = N_BACKGROUND, id = "sp") {
  bg <- matrix(numeric(), ncol = 2, dimnames = list(NULL, c("lon", "lat")))
  seen <- numeric()
  for (t in seq_len(MAX_INTENTOS_BG)) {
    if (nrow(bg) >= n) break
    set.seed(SEED + t)
    pts <- terra::spatSample(mask1, size = N_LOTE_BG, method = "random", as.points = TRUE, na.rm = TRUE)
    if (!inherits(pts, "SpatVector") || nrow(pts) == 0L) next
    xy <- terra::crds(pts)
    cells <- terra::cellFromXY(mask1, xy)
    ok <- !is.na(cells) & !(cells %in% c(occ_cells, seen)) & !duplicated(cells)
    if (!any(ok)) next
    xy <- xy[ok, , drop = FALSE]
    cells <- cells[ok]
    bg <- rbind(bg, xy)
    seen <- c(seen, cells)
    bg <- unique(bg)
    logg(id, " background intento ", t, " valido acumulado=", nrow(bg))
  }
  if (nrow(bg) > n) bg <- bg[seq_len(n), , drop = FALSE]
  bg
}

# PCA único ajustado a BIO originales de presencias ----
preparar_pca <- function(vals_ambiente) {
  vals <- as.data.frame(vals_ambiente)
  check(nrow(vals) >= MIN_PRESENCIAS, "Muestra ambiental insuficiente para PCA")
  check(all(stats::complete.cases(vals)), "PCA: ambiente de M con valores BIO incompletos")
  sdv <- vapply(vals, stats::sd, numeric(1), na.rm = TRUE)
  keep <- names(sdv)[is.finite(sdv) & sdv > 0]
  check(length(keep) >= 2L, "PCA: menos de 2 BIO con varianza positiva")
  vals <- vals[, keep, drop = FALSE]
  pca <- stats::prcomp(vals, center = TRUE, scale. = TRUE)
  prop <- (pca$sdev ^ 2) / sum(pca$sdev ^ 2)
  acum <- cumsum(prop)
  k <- which(acum >= PCA_VAR_EXPLICADA)[1]
  check(!is.na(k) && k >= 1L && k <= ncol(pca$rotation), "PCA no alcanzo 95% de varianza")
  list(pca = pca, vars = keep, prop = prop, acum = acum, k = k,
       n_ajuste = nrow(vals), origen = "BIO_ocurrencias_aceptadas_PCA_UNICO")
}

auc_presencia_background <- function(p, bg) {
  p <- as.numeric(p); bg <- as.numeric(bg)
  if (!length(p) || !length(bg) || any(!is.finite(c(p,bg))))
    stop("AUC: predicciones no finitas o conjunto vacio")
  rr <- rank(c(p,bg), ties.method="average")
  as.numeric((sum(rr[seq_along(p)]) - length(p)*(length(p)+1)/2) /
             (length(p)*length(bg)))
}

# Validación espacial de cuatro folds (220 ajustes) ----
validacion_pca_unico <- function(id, vals_occ_pc, vals_bg_pc, pca_info, cv_info, fc, rm) {
  check(is.numeric(rm) && all(is.finite(rm)) && all(rm > 0), "RM debe ser numerico, positivo y finito")
  check(length(fc) > 0 && all(fc %in% FC), "FC no reconocidas")
  grupos_p <- cv_info$user_grp$occs.grp
  grupos_b <- cv_info$user_grp$bg.grp
  check(identical(names(vals_occ_pc), names(vals_bg_pc)),
        paste(id, "PCA unico: columnas distintas entre presencia y background"))
  check(ncol(vals_occ_pc) == pca_info$k,
        paste(id, "PCA unico: numero de componentes inconsistente"))
  resultado <- vector("list", BLOCK_K * length(fc) * length(rm))
  z <- 0L
  for (fold in seq_len(BLOCK_K)) {
    ip_tr <- which(grupos_p != fold); ip_te <- which(grupos_p == fold)
    ib_tr <- which(grupos_b != fold); ib_te <- which(grupos_b == fold)
    check(length(ip_tr) >= MIN_PRESENCIAS && length(ip_te) >= BLOCK_MIN_PRES_TEST,
          paste(id, "fold", fold, "sin presencias suficientes"))
    check(length(ib_tr) >= 500L && length(ib_te) >= BLOCK_MIN_BG_TEST,
          paste(id, "fold", fold, "sin background suficiente"))
    logg(id, " CV Muscarella fold ", fold, "/", BLOCK_K,
         " | PCA UNICO de presencias n=", pca_info$n_ajuste,
         " | PCs=", pca_info$k, " | BIO=", length(pca_info$vars))
    p_tr <- vals_occ_pc[ip_tr,,drop=FALSE]
    p_te <- vals_occ_pc[ip_te,,drop=FALSE]
    b_tr <- vals_bg_pc[ib_tr,,drop=FALSE]
    b_te <- vals_bg_pc[ib_te,,drop=FALSE]
    xtrain <- rbind(p_tr,b_tr)
    ytrain <- c(rep(1L,nrow(p_tr)),rep(0L,nrow(b_tr)))
    check(all(stats::complete.cases(xtrain)) &&
          all(stats::complete.cases(p_te)) && all(stats::complete.cases(b_te)),
          paste(id,"fold",fold,"PCA produjo valores faltantes"))
    for (f in fc) for (r in rm) {
      z <- z+1L
      fc_maxnet <- tolower(as.character(f))
      check(grepl("^[lqhp]+$", fc_maxnet) && nchar(fc_maxnet) > 0L,
            paste(id, "FC invalida para maxnet:", f))
      fase_cv <- "FORMULA"
      logg(id, " CV fold=",fold,"/",BLOCK_K," | FC=",f," | RM=",r," | iniciando")
      intento <- tryCatch({
        formula <- maxnet::maxnet.formula(ytrain, xtrain, classes = fc_maxnet)
        check(length(attr(stats::terms(formula), "term.labels")) > 0L,
              paste(id, "formula maxnet sin predictores:", f))
        fase_cv <- "AJUSTE_MAXNET"
        mod <- maxnet::maxnet(p = ytrain, data = xtrain, f = formula,
                             regmult = as.numeric(r))
        fase_cv <- "PREDICCIONES_CLOGLOG"
        sp_tr <- as.numeric(stats::predict(mod, p_tr, type = "cloglog"))
        sb_tr <- as.numeric(stats::predict(mod, b_tr, type = "cloglog"))
        sp_te <- as.numeric(stats::predict(mod, p_te, type = "cloglog"))
        sb_te <- as.numeric(stats::predict(mod, b_te, type = "cloglog"))
        fase_cv <- "CONTROL_CLOGLOG"
        check(length(sp_tr)==nrow(p_tr) && length(sb_tr)==nrow(b_tr) &&
              length(sp_te)==nrow(p_te) && length(sb_te)==nrow(b_te),
              "Prediccion maxnet: longitudes incompatibles")
        check(all(is.finite(c(sp_tr,sb_tr,sp_te,sb_te))),
              "Prediccion maxnet: idoneidades no finitas")
        fase_cv <- "UMBRAL_T10"
        umbral_cv <- as.numeric(stats::quantile(sp_tr, .10, names = FALSE))
        TRUE
      }, error = function(e) e)
      fallo <- inherits(intento,"error")
      motivo <- if (fallo) paste0(id," | Muscarella fold=",fold," | FC=",f,
        " | RM=",r," | fase=",fase_cv," | error: ",conditionMessage(intento)) else ""
      if (fallo) logg("CANDIDATO_NO_EVALUABLE: ",motivo) else
        logg(id," CV fold=",fold," | FC=",f," | RM=",r," | OK")
      resultado[[z]] <- data.frame(
        ID_ESPECIE=id,FOLD=fold,fc=f,rm=as.numeric(r),
        N_PC_FOLD=pca_info$k,VAR_PCA_FOLD=pca_info$acum[pca_info$k],
        N_PRES_TRAIN=nrow(p_tr),N_PRES_TEST=nrow(p_te),
        N_BG_TRAIN=nrow(b_tr),N_BG_TEST=nrow(b_te),
        auc.train.fold=if (fallo) NA_real_ else auc_presencia_background(sp_tr,sb_tr),
        auc.val.fold=if (fallo) NA_real_ else auc_presencia_background(sp_te,sb_te),
        or.10p.fold=if (fallo) NA_real_ else mean(sp_te < umbral_cv),
        T10_TRAIN_FOLD=if (fallo) NA_real_ else umbral_cv,
        ESTADO_AJUSTE=if (fallo) "ERROR_MAXNET" else "OK",
        DETALLE_ERROR=motivo,stringsAsFactors=FALSE)
    }
    base::rm(p_tr,p_te,b_tr,b_te,xtrain)
    invisible(gc(verbose=FALSE))
    logg(id," validacion PCA unico/Muscarella: fold ",fold,"/",BLOCK_K,
         " concluido; ",length(fc)*length(rm)," ajustes maxnet")
  }
  df <- do.call(rbind,resultado)
  check(nrow(df) == 220L && !anyDuplicated(df[c("FOLD", "fc", "rm")]), "Se requieren 220 combinaciones fold/FC/RM unicas")
  AUD$validacion_folds <- df
  resumir <- function(v) {
    if (length(v)!=BLOCK_K || any(!is.finite(v)))
      return(c(mean=NA_real_, sd=NA_real_))
    c(mean=mean(v),sd=stats::sd(v))
  }
  fila <- list(); j <- 0L
  for (f in fc) for (r in rm) {
    j <- j+1L
    sub <- df[df$fc==f & df$rm==r,,drop=FALSE]
    check(nrow(sub)==BLOCK_K,paste("CV Muscarella incompleta",f,r))
    completos <- all(sub$ESTADO_AJUSTE == "OK")
    aa <- resumir(sub$auc.val.fold)
    tt <- resumir(sub$auc.train.fold)
    oo <- resumir(sub$or.10p.fold)
    dd <- resumir(sub$auc.train.fold-sub$auc.val.fold)
    fila[[j]] <- data.frame(fc=f,rm=as.numeric(r),
                            auc.train=unname(tt["mean"]), auc.train.sd=unname(tt["sd"]),
                            auc.val.avg=unname(aa["mean"]), auc.val.sd=unname(aa["sd"]),
                            auc.diff.avg=unname(dd["mean"]), auc.diff.sd=unname(dd["sd"]),
                            or.10p.avg=unname(oo["mean"]), or.10p.sd=unname(oo["sd"]),
                            FOLDS_VALIDOS=sum(sub$ESTADO_AJUSTE == "OK"),
                            CV_COMPLETA=completos,
                            ESTADO_CV=if(completos) "COMPLETA" else "NO_EVALUABLE_ERROR_MAXNET",
                            stringsAsFactors=FALSE)
  }
  do.call(rbind,fila)
}

# Bloques geográficos lat_lon ----
crear_particiones_muscarella <- function(occ_xy, bg_df, id) {
  occ <- as.matrix(occ_xy[, c("longitude", "latitude"), drop=FALSE])
  bg <- as.matrix(bg_df[, c("longitude", "latitude"), drop=FALSE])
  check(nrow(occ) >= BLOCK_K * BLOCK_MIN_PRES_TEST,
        paste(id, "presencias insuficientes para cuatro grupos"))
  check(all(is.finite(occ)) && all(is.finite(bg)),
        paste(id,"coordenadas no finitas antes de get.block"))
  grupos <- ENMeval::get.block(occs=occ, bg=bg, orientation="lat_lon")
  occ_folds <- as.integer(grupos$occs.grp)
  bg_folds <- as.integer(grupos$bg.grp)
  check(length(occ_folds)==nrow(occ) && length(bg_folds)==nrow(bg) &&
        all(is.finite(occ_folds)) && all(is.finite(bg_folds)),
        paste(id,"particiones Muscarella incompletas"))
  check(identical(sort(unique(occ_folds)), seq_len(BLOCK_K)),
        paste(id,"get.block no genero cuatro grupos de ocurrencias"))
  conteo_occ <- tabulate(occ_folds, nbins=BLOCK_K)
  conteo_bg <- tabulate(bg_folds, nbins=BLOCK_K)
  check(all(conteo_occ >= BLOCK_MIN_PRES_TEST),
        paste(id,"pocas ocurrencias por grupo: ", paste(conteo_occ,collapse=",")))
  check(all(conteo_bg >= BLOCK_MIN_BG_TEST),
        paste(id,"pocos puntos background por grupo: ", paste(conteo_bg,collapse=",")))
  diagnostico <- data.frame(
    FOLD=seq_len(BLOCK_K), N_PRESENCIAS_EVAL=conteo_occ,
    N_BACKGROUND_EVAL=conteo_bg, BLOCK_SIZE_M=NA_real_,
    METODO="ENMeval_get.block", ORIENTACION="lat_lon",
    DESCRIPCION="Divisiones por latitud y longitud; no define distancias fijas",
    stringsAsFactors=FALSE)
  AUD$diagnostico_bloques <- diagnostico
  AUD$autocorrelacion <- data.frame(
    METODO="MUSCARELLA_2014_GET_BLOCK", FOLDS=BLOCK_K,
    ORIENTACION="lat_lon", TAMANO_BLOQUE_METROS=NA_real_,
    AUTOCORRELACION_ESTIMADA=FALSE,
    JUSTIFICACION="Grupos geograficos determinados por ocurrencias, no por variogramas")
  AUD$asignaciones <- data.frame(
    ID_ESPECIE=id,
    TIPO=c(rep("PRESENCIA",nrow(occ)),rep("BACKGROUND",nrow(bg))),
    LONGITUD=c(occ[,1],bg[,1]),LATITUD=c(occ[,2],bg[,2]),
    FOLD=c(occ_folds,bg_folds), stringsAsFactors=FALSE)
  logg(id," Muscarella get.block (lat_lon): presencias por fold=",
       paste(conteo_occ,collapse=","),"; background por fold=",
       paste(conteo_bg,collapse=","))
  list(user_grp=list(occs.grp=occ_folds,bg.grp=bg_folds),
       resumen=diagnostico)
}

# Transformación de predictores en disco ----
crear_pc_rasters <- function(env_mask, pca_obj, outdir) {
  vars <- pca_obj$vars
  pca <- pca_obj$pca
  k <- pca_obj$k
  env_sub <- env_mask[[vars]]
  pcs <- vector("list", k)
  for (j in seq_len(k)) {
    coefj <- pca$rotation[, j]
    mu <- pca$center[vars]
    sc <- pca$scale[vars]
    funj <- function(v) {
      if (is.null(dim(v))) v <- matrix(v,nrow=1L)
      ok <- stats::complete.cases(v)
      out <- rep(NA_real_, nrow(v))
      if (any(ok)) {
        z <- sweep(v[ok, , drop = FALSE], 2, mu, "-")
        z <- sweep(z, 2, sc, "/")
        out[ok] <- as.numeric(z %*% coefj)
      }
      out
    }
    pcs[[j]] <- terra::app(env_sub, fun = funj,
                           filename = file.path(outdir, paste0("PC", j, ".tif")), overwrite = TRUE,
                           wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES")))
    names(pcs[[j]]) <- paste0("PC", j)
  }
  do.call(c, pcs)
}

pred_fun <- function(model, data, ...) {
  x <- as.data.frame(data)
  z <- as.numeric(stats::predict(model, newdata = x, type = "cloglog"))
  if (length(z) != nrow(x)) stop("predict.maxnet no devolvio 1 valor por celda")
  z
}

paleta_idoneidad <- function(n=512L) {
  anclas <- c("#386AA8", "#2494A9", "#35B7A3", "#75C86C", "#F0E94B")
  posiciones <- c(0, .25, .50, .72, 1)
  vapply(seq(0, 1, length.out=n), function(v) {
    k <- max(1L, min(length(posiciones)-1L,
                     findInterval(v, posiciones, all.inside=TRUE)))
    t <- (v-posiciones[k])/(posiciones[k+1L]-posiciones[k])
    extremos <- grDevices::col2rgb(anclas[c(k,k+1L)])
    rgb <- round(extremos[,1L]*(1-t) + extremos[,2L]*t)
    grDevices::rgb(rgb[1L],rgb[2L],rgb[3L],maxColorValue=255)
  }, character(1L))
}

plot_two_panel <- function(outfile,species_label,subtag,m_sf,occ_xy,pred_raster,pred_thr) {
  dir.create(dirname(outfile), recursive=TRUE, showWarnings=FALSE)
  colores <- paleta_idoneidad(180L)
  grDevices::png(outfile, width=2600, height=1400, res=175, bg="white")
  on.exit(grDevices::dev.off(), add=TRUE)
  graphics::layout(matrix(c(1,2,3), nrow=1), widths=c(1,1,.10))
  graphics::par(oma=c(.8,.8,2.1,.8), mar=c(3.4,3.4,2,.6), family="sans")
  dibujar_puntos <- function() {
    graphics::points(occ_xy$longitude,occ_xy$latitude,pch=21,
                     bg="#E7352D",col="white",lwd=.65,cex=.85)
  }
  terra::plot(pred_raster, col=colores,range=c(0,1),legend=FALSE,
              main="Idoneidad continua (cloglog)",axes=TRUE)
  graphics::plot(sf::st_geometry(m_sf),add=TRUE,border="gray35",lwd=.7)
  dibujar_puntos()
  graphics::par(mar=c(3.4,3.4,2,.6))
  terra::plot(pred_thr, col=c("#E7E7E7","#17733F"),
              type="classes",breaks=c(-.5,.5,1.5),legend=FALSE,
              main="Idoneidad binaria (T10)",axes=TRUE)
  graphics::plot(sf::st_geometry(m_sf),add=TRUE,border="gray35",lwd=.7)
  dibujar_puntos()
  graphics::par(mar=c(3.4,.2,2,1))
  graphics::plot.new()
  graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
  ys <- seq(.09,.91,length.out=length(colores)+1L)
  for (q in seq_along(colores))
    graphics::rect(.20,ys[q],.55,ys[q+1L],col=colores[q],border=NA)
  graphics::axis(4,at=seq(.09,.91,length.out=3),labels=c("0","0,5","1"),
                 las=1,cex.axis=.78,tick=FALSE,line=-.35)
  graphics::mtext("Cloglog",side=3,line=.4,cex=.8)
  graphics::mtext(paste0(species_label," | ",subtag),side=3,outer=TRUE,line=.5,
                  cex=1.05,font=3)
  invisible(outfile)
}
paises <- rnaturalearth::ne_countries(scale = 10, returnclass = "sf")
paises <- sf::st_transform(paises, 4326)
colombia_sf <- paises[as.character(paises$admin) == "Colombia", , drop = FALSE]
check(nrow(colombia_sf) == 1L, "No se identifico Colombia de forma unica en Natural Earth")

# Proyección nacional y diagnóstico estricto de novedad ----
proyectar_colombia_y_mop <- function(id,bio_completo,pc_m,modelo,pca_info,umbral) {
  colombia_v <- terra::vect(colombia_sf)
  bio_co <- terra::crop(bio_completo, colombia_v, snap = "near")
  bio_co <- terra::mask(bio_co, colombia_v)
  check(terra::nlyr(bio_co) == 19L, paste(id, "BIO Colombia incompleto"))
  dir_pc_co <- file.path(DIR_CO, "COMPONENTES_PCA")
  dir.create(dir_pc_co, recursive = TRUE, showWarnings = FALSE)
  pc_co <- crear_pc_rasters(bio_co, pca_info, dir_pc_co)
  names(pc_co) <- names(pc_m)
  ruta_co <- file.path(DIR_CO, paste0(id, "_COLOMBIA_cloglog.tif"))
  pred_co <- terra::predict(pc_co,modelo,fun=pred_fun,na.rm=TRUE,filename=ruta_co,
    overwrite=TRUE,wopt=list(gdal=c("COMPRESS=LZW","TILED=YES")))
  # Binario nacional explícito, sin modificar las predicciones ni aplicar MOP.
  terra::writeRaster(pred_co>=umbral,file.path(DIR_CO,paste0(id,"_COLOMBIA_BINARIO_T10.tif")),
    overwrite=TRUE,wopt=list(datatype="INT1U",NAflag=255,gdal=c("COMPRESS=LZW","TILED=YES")))
  check(terra::nlyr(pred_co) == 1L, "Colombia requiere una banda continua")
  mins <- vapply(seq_len(terra::nlyr(pc_m)), function(i)
    as.numeric(terra::global(pc_m[[i]], "min", na.rm=TRUE)[1,1]), numeric(1))
  maxs <- vapply(seq_len(terra::nlyr(pc_m)), function(i)
    as.numeric(terra::global(pc_m[[i]], "max", na.rm=TRUE)[1,1]), numeric(1))
  check(all(is.finite(mins) & is.finite(maxs)), "MOP: rango ambiental M invalido")
  flags <- lapply(seq_len(terra::nlyr(pc_co)), function(i) {
    (pc_co[[i]] < mins[i]) | (pc_co[[i]] > maxs[i])
  })
  mop_bin <- terra::app(do.call(c, flags), fun = function(v) {
    if (is.null(dim(v))) return(if (anyNA(v)) NA_integer_ else as.integer(any(v)))
    out <- rep(NA_integer_, nrow(v))
    ok <- stats::complete.cases(v)
    out[ok] <- as.integer(rowSums(v[ok, , drop=FALSE] != 0) > 0)
    out
  }, filename=file.path(DIR_MOP, paste0(id, "_COLOMBIA_MOP_BASICO.tif")),
  overwrite=TRUE, wopt=list(gdal=c("COMPRESS=LZW", "TILED=YES")))
  names(mop_bin) <- "extrapolacion_estricta"
  ruta_mop <- file.path(DIR_MOP, paste0(id, "_COLOMBIA_MOP_BASICO.tif"))
  rm(flags)
  invisible(gc(verbose=FALSE))
  tab <- terra::freq(mop_bin, digits = 0)
  n_1 <- if (is.null(tab) || !nrow(tab)) 0 else sum(tab$count[tab$value == 1], na.rm = TRUE)
  n_0 <- if (is.null(tab) || !nrow(tab)) 0 else sum(tab$count[tab$value == 0], na.rm = TRUE)
  n_total <- n_1 + n_0
  check(n_total > 0, "MOP Colombia sin celdas con informacion valida")
  salida <- data.frame(ID_ESPECIE = id, METODO = "MOP_BASICO_RANGOS_PC_EQUIVALENTE",
                       M = "CN10_TERRESTRE", G = "COLOMBIA",
                       VARIABLES = paste(names(pc_m), collapse = ";"),
                       CALCULATE_DISTANCE = FALSE,
                       CELDAS_EXTRAP_ESTRICTA = n_1,
                       CELDAS_SIN_EXTRAP_ESTRICTA = n_0,
                       PORCENTAJE_CELDAS_ESTRICTAS = 100 * n_1 / n_total,
                       T10 = umbral, RASTER_CONTINUO_COLOMBIA = ruta_co,
                       RASTER_MOP_BASICO = ruta_mop,
                       stringsAsFactors = FALSE)
  AUD$resumen_extrapolacion <- salida
  logg(id, " MOP basico concluido: ", round(100*n_1/n_total, 2),
       "% de celdas validas con extrapolacion estricta")
  rm(pc_co,bio_co); invisible(gc(verbose=FALSE))
  unlink(dir_pc_co,recursive=TRUE,force=TRUE)
  salida
}

generar_figura_definitiva <- function(id, especie, pred_co, occ_xy, upra, umbral) {
  check(!is.null(upra), "Figura definitiva exige capa UPRA real")
  check(length(umbral)==1L && is.finite(umbral) && umbral>0 && umbral<1,
        "Figura definitiva: T10 fuera de rango (0,1)")
  figdir <- file.path(DIR_MAP, "SELECCIONADO")
  dir.create(figdir, recursive=TRUE, showWarnings=FALSE)
  png_file <- file.path(figdir, paste0(id, "_ARTICULO.png"))
  pdf_file <- file.path(figdir, paste0(id, "_ARTICULO.pdf"))
  bb <- sf::st_bbox(colombia_sf)
  margen_izq <- .10; margen_der <- .12; margen_sup <- .035; margen_inf <- .76
  xmin <- as.numeric(bb["xmin"])-margen_izq
  xmax <- as.numeric(bb["xmax"])+margen_der
  ymin <- as.numeric(bb["ymin"])-margen_inf
  ymax <- as.numeric(bb["ymax"])+margen_sup
  xr <- xmax-xmin; yr <- ymax-ymin
  cx <- function(v) xmin+v*xr
  cy <- function(v) ymin+v*yr
  col_r <- paleta_idoneidad(512L)
  upra_col <- c("#76216F", "#AD66A6", "#DFC3DE")
  fmt_t10 <- function(v) gsub("\\.", ",", sprintf("%.3f",v))
  check(terra::compareGeom(pred_co, upra, stopOnError=FALSE),
        "Figura definitiva: raster UPRA no coincide con prediccion")
  if (!terra::is.lonlat(pred_co)) stop("Figura: se espera raster lon/lat")
  puntos <- occ_xy[is.finite(occ_xy$longitude) & is.finite(occ_xy$latitude),,drop=FALSE]
  if (nrow(puntos)) {
    puntos_sf <- sf::st_as_sf(puntos, coords=c("longitude","latitude"),
                              crs=4326, remove=FALSE)
    puntos <- puntos[lengths(sf::st_intersects(puntos_sf,colombia_sf))>0L,,drop=FALSE]
  }
  dibujar <- function() {
    graphics::par(family="sans",mar=c(1.55,2.15,.08,.08),
                  xaxs="i",yaxs="i",mgp=c(1.65,.35,0),cex=.95)
    terra::plot(pred_co,col=col_r,range=c(0,1),legend=FALSE,axes=FALSE,
                xlim=c(xmin,xmax),ylim=c(ymin,ymax),main="",box=FALSE)
    terra::plot(upra,col=grDevices::adjustcolor(upra_col,alpha.f=.88),
                type="classes",breaks=c(.5,1.5,2.5,3.5),
                legend=FALSE,axes=FALSE,add=TRUE)
    graphics::plot(sf::st_geometry(colombia_sf),add=TRUE,col=NA,
                   border="black",lwd=1.05)
    if (nrow(puntos)) graphics::points(puntos$longitude,puntos$latitude,
                  pch=21,bg="#E7352D",col="white",lwd=.60,cex=.75)
    xt <- pretty(c(xmin,xmax),n=3)
    xt <- xt[xt>=xmin+.01 & xt<=xmax-.01]
    yt <- pretty(c(ymin,ymax),n=3)
    yt <- yt[yt>=ymin+.01 & yt<=ymax-.01]
    graphics::axis(1,at=xt,
       labels=ifelse(xt<0,paste0(abs(xt),"° W"),paste0(xt,"° E")),
       cex.axis=.77,tck=-.009)
    graphics::axis(2,at=yt,
       labels=ifelse(yt==0,"0°",ifelse(yt>0,paste0(yt,"° N"),paste0(abs(yt),"° S"))),
       las=1,cex.axis=.77,tck=-.009)
    graphics::box(lwd=1.05)
    nx <- cx(.105); ny <- cy(.93)
    ancho <- xr*.020; alto <- yr*.054
    graphics::polygon(c(nx,nx-ancho,nx,nx+ancho),
                      c(ny,ny-alto,ny-alto*.62,ny-alto),
                      col="black",border="black",lwd=.7)
    graphics::text(nx,ny+yr*.024,"N",cex=1.02,font=1)
    lx <- cx(.73); ly <- cy(.91); sy <- yr*.031
    graphics::text(lx,ly,especie,adj=c(0,.5),cex=.88,font=4)
    graphics::points(lx+xr*.012,ly-sy,pch=21,bg="#E7352D",
                     col="white",lwd=.60,cex=.75)
    graphics::text(lx+xr*.035,ly-sy,"Ocurrencias",adj=c(0,.5),cex=.81)
    graphics::text(lx,ly-2*sy,"Áreas aptas para cacao:",adj=c(0,.5),cex=.78)
    swy <- ly-2.85*sy
    for (k in 1:3) {
      xx <- lx+xr*c(0,.100,.210)[k]
      graphics::rect(xx,swy-yr*.005,xx+xr*.015,swy+yr*.006,
                     col=upra_col[k],border=NA)
      graphics::text(xx+xr*.021,swy,c("Alta","Media","Baja")[k],
                     adj=c(0,.5),cex=.76)
    }
    sur <- as.numeric(bb["ymin"])
    yb <- ymin + margen_inf*.53
    alto_barra <- yr*.010
    etiquetas_y <- ymin + margen_inf*.25
    check(yb + 1.8*alto_barra < sur && etiquetas_y > ymin,
          "Figura: margen inferior insuficiente")
    lat_ref <- 4.0
    tramo <- 250/(111.32*cos(lat_ref*pi/180))
    xesc <- cx(.08)
    graphics::rect(xesc,yb,xesc+tramo,yb+alto_barra,col="black",border="black",lwd=.8)
    graphics::rect(xesc+tramo,yb,xesc+2*tramo,yb+alto_barra,
                   col="white",border="black",lwd=.8)
    graphics::text(c(xesc,xesc+tramo,xesc+2*tramo),yb+yr*.025,
                   c("0","250","500 km"),cex=.72,font=1)
    bar_x0 <- cx(.66); bar_x1 <- cx(.96)
    n <- length(col_r)
    for (j in seq_len(n)) {
      a <- bar_x0+(bar_x1-bar_x0)*(j-1)/n
      b <- bar_x0+(bar_x1-bar_x0)*j/n
      graphics::rect(a,yb,b,yb+alto_barra*1.4,col=col_r[j],border=NA)
    }
    graphics::rect(bar_x0,yb,bar_x1,yb+alto_barra*1.4,border="black",lwd=.8)
    xt10 <- bar_x0+(bar_x1-bar_x0)*umbral
    graphics::segments(xt10,yb-alto_barra*.30,xt10,yb+alto_barra*1.65,lwd=1.20)
    graphics::text(bar_x0,etiquetas_y,"0,0",cex=.72,font=1,adj=c(.5,.5))
    graphics::text(bar_x1,etiquetas_y,"1,0",cex=.72,font=1,adj=c(.5,.5))
    graphics::text(xt10,etiquetas_y,fmt_t10(umbral),cex=.72,font=1,adj=c(.5,.5))
  }
  grDevices::png(png_file,width=1950,height=2500,res=300,bg="white")
  tryCatch(dibujar(),finally=grDevices::dev.off())
  grDevices::pdf(pdf_file,width=6.50,height=8.33,family="Helvetica",bg="white")
  tryCatch(dibujar(),finally=grDevices::dev.off())
  c(PNG=png_file,PDF=pdf_file)
}

finalizar_productos_nacionales <- function(id,especie,pred_ruta,occ_xy,umbral) {
  pred <- terra::rast(pred_ruta)
  u <- leer_upra(id,pred,reutilizar=FALSE)
  sel <- seleccion_y_t10(id,RESUMEN_XLSX)
  check(abs(sel$t10-umbral)<1e-10,"T10 Excel/predicción inconsistente")
  res <- calcular_coincidencia_final(id,pred,u,sel)
  figs <- generar_figura_definitiva(id,especie,pred,occ_xy,u,umbral)
  list(figura=unname(figs["PNG"]),upra=upra_archivo(id),tabla=res$xlsx)
}

# Ajuste SWD: una presencia por celda, fondo y 55 modelos ----
fit_sp <- function(i) {
  id <- manifest$ID_ESPECIE[i]
  sp <- manifest$ESPECIE[i]
  logg("INICIO ", id, " / ", sp)
  d <- dec[dec$ID_ESPECIE == id, , drop = FALSE]
  apt <- d[d$APTO_CALIBRACION_BIO19_CN10_TERRESTRE == "TRUE", , drop = FALSE]
  check(nrow(apt) == as.integer(manifest$N_CANDIDATAS_MOD[i]), paste(id, "N_CANDIDATAS_MOD inconsistente"))
  check(nrow(apt) >= MIN_PRESENCIAS, paste(id, "menos de ", MIN_PRESENCIAS, " presencias candidatas"))
  gpkg <- manifest$GPKG_CN10_TERRESTRE[i]
  check(file.exists(gpkg), paste(id, "falta GPKG CN10_TERRESTRE"))
  m <- terra::vect(gpkg)
  check(nrow(m) > 0, paste(id, "GPKG vacio"))
  m_sf <- sf::st_read(gpkg, quiet = TRUE)
  rutas <- unname(as.character(manifest[i, paste0("RUTA_BIO", 1:19)]))
  check(all(file.exists(rutas)), paste(id, "faltan TIFF BIO"))
  bio <- terra::rast(rutas)
  names(bio) <- paste0("BIO", 1:19)
  check(terra::is.lonlat(bio), paste(id, "BIO no geograficas"))
  tmp_sp <- tempfile(pattern = paste0("MOD_", id, "_"), tmpdir = tempdir())
  dir.create(tmp_sp, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_sp, recursive = TRUE, force = TRUE), add = TRUE)
  bio_crop <- terra::crop(bio, m, snap = "near",
                          filename = file.path(tmp_sp, "BIO_CROP.tif"), overwrite = TRUE,
                          wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES")))
  bio_mask <- terra::mask(bio_crop, m,
                          filename = file.path(tmp_sp, "BIO_MASK.tif"), overwrite = TRUE,
                          wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES")))
  xy_aud <- numeric_coords(apt)
  check(all(apt$DENTRO_CN10_TERRESTRE == "TRUE"),
        paste(id, "ocurrencias elegibles no declaradas dentro de CN10 terrestre"))
  check(all(!is.na(terra::cellFromXY(bio_crop[[1]], xy_aud))),
        paste(id, "ocurrencias elegibles fuera de BIO_CROP; revisar CRS y geometria"))
  bio_original_occ <- extract_vals(bio, xy_aud)
  bio_crop_occ <- extract_vals(bio_crop, xy_aud)
  bio_mascara_occ <- extract_vals(bio_mask, xy_aud)
  validas_original <- stats::complete.cases(bio_original_occ)
  validas_crop <- stats::complete.cases(bio_crop_occ)
  validas_mascara <- stats::complete.cases(bio_mascara_occ)
  cuales_bio_na <- function(z) {
    x <- unlist(z, use.names=TRUE)
    v <- suppressWarnings(as.numeric(x))
    ii <- which(is.na(v) | !is.finite(v))
    if (!length(ii)) "" else paste(names(x)[ii], collapse=";")
  }
  dif_crop <- abs(as.matrix(bio_crop_occ) - as.matrix(bio_original_occ))
  delta_max <- apply(dif_crop, 1, function(v) {
    if (any(!is.finite(v))) return(NA_real_)
    max(v)
  })
  coincide_crop <- validas_crop & apply(
    dif_crop <= (1e-5 + 1e-6 * abs(as.matrix(bio_original_occ))),
    1L, function(z) all(!is.na(z) & z))
  aud <- data.frame(
    ID_ESPECIE=id, FILA_APTA=seq_len(nrow(apt)),
    LONGITUD=xy_aud[,1], LATITUD=xy_aud[,2],
    BIO_ORIGINALES_COMPLETAS=validas_original,
    BIO_CROP_COMPLETAS=validas_crop,
    BIO_CROP_CONCUERDA_ORIGINAL=coincide_crop,
    MAX_DIFERENCIA_ABS_BIO_CROP=delta_max,
    BIO_MASCARA_COMPLETAS=validas_mascara,
    BIO_ORIGINALES_NA=vapply(seq_len(nrow(apt)), function(j)
      cuales_bio_na(bio_original_occ[j,,drop=TRUE]), character(1)),
    BIO_MASCARA_NA=vapply(seq_len(nrow(apt)), function(j)
      cuales_bio_na(bio_mascara_occ[j,,drop=TRUE]), character(1)),
    ACCION=ifelse(!validas_original, "DETENER_BIO_ORIGINAL_INCOMPLETA",
                  ifelse(!validas_mascara, "ENTRENAR_CON_BIO_ORIGINAL_SWD",
                         ifelse(!coincide_crop, "ENTRENAR_CON_BIO_ORIGINAL_SWD_DISCREPANCIA_CROP",
                                "ENTRENAR_CON_BIO_ORIGINAL_SWD"))),
    stringsAsFactors=FALSE
  )
  AUD$auditoria_bio <- aud
  archivo_aud <- "hoja BIO_ORIGINAL en PARTICIONES_MUSCARELLA.xlsx"
  check(all(validas_original), paste0(id," BIO originales incompletas: ",
    sum(!validas_original),". Revisar ",archivo_aud))
  logg(id, " auditoria BIO: ", nrow(aud), " ocurrencias con BIO originales completas; ",
       sum(!validas_mascara), " con NA tras mascara; ", sum(!coincide_crop),
       " con discrepancia en BIO_CROP. Se usan BIO ORIGINALES para entrenamiento SWD;",
       " no se escriben/restauran celdas en raster M.")
  ref_ok <- terra::app(bio_mask, fun = function(v) as.integer(stats::complete.cases(v)),
                       filename = file.path(tmp_sp, "VALID_MASK.tif"), overwrite = TRUE)
  ref_ok <- terra::ifel(ref_ok == 1, 1, NA)
  valid_cells <- as.numeric(terra::global(!is.na(ref_ok), "sum", na.rm = TRUE)[1, 1])
  check(valid_cells <= MAX_CELDAS_VALIDAS, paste(id, "supera limite precautorio de celdas validas:", format(valid_cells, big.mark = ",")))
  logg(id, " celdas validas en M terrestre: ", format(valid_cells, big.mark = ","))
  cells_occ <- terra::cellFromXY(ref_ok, xy_aud)
  check(all(!is.na(cells_occ)), paste(id, "presencias fuera del raster enmascarado"))
  idx <- !duplicated(cells_occ)
  xy_use <- xy_aud[idx, , drop = FALSE]
  cells_occ <- cells_occ[idx]
  check(nrow(xy_use)==REF$N_PRES[match(id,REF$ID)],paste(id,"presencias por celda distintas del histórico"))
  vals_occ_raw <- bio_original_occ[idx,,drop=FALSE]
  rownames(vals_occ_raw) <- NULL
  check(all(stats::complete.cases(vals_occ_raw)), paste(id,
        "BIO originales incompletas tras deduplicacion; revisar ", archivo_aud))
  bg_xy <- sample_background(ref_ok, occ_cells = unique(cells_occ), n = N_BACKGROUND, id = id)
  check(nrow(bg_xy) >= 500L, paste(id, "background insuficiente"))
  vals_bg_raw <- extract_vals(bio_mask, bg_xy)
  ok_bg <- stats::complete.cases(vals_bg_raw)
  bg_xy <- bg_xy[ok_bg, , drop = FALSE]
  vals_bg_raw <- vals_bg_raw[ok_bg, , drop = FALSE]
  check(nrow(bg_xy)==N_BACKGROUND,paste(id,"se requieren 10.000 puntos de fondo válidos"))
  pca_info <- preparar_pca(vals_occ_raw)
  check(pca_info$k==6L && pca_info$acum[pca_info$k]>=PCA_VAR_EXPLICADA,
        paste(id,"no se reproducen los seis componentes históricos"))
  logg(id, " PCA ocurrencias (n=", pca_info$n_ajuste, ") con ", length(pca_info$vars), " BIO | PCs retenidos=", pca_info$k,
       " | var. acumulada=", round(pca_info$acum[pca_info$k], 4))
  pc_rasters <- crear_pc_rasters(bio_crop, pca_info, DIR_PC)
  check(terra::nlyr(pc_rasters) == pca_info$k, paste(id, "numero de PC raster inconsistente"))
  pc_cols <- paste0("PC", seq_len(pca_info$k))
  transformar_pc <- function(vals) {
    tab <- as.data.frame(vals)[,pca_info$vars,drop=FALSE]
    z <- stats::predict(pca_info$pca, newdata=tab)[,seq_len(pca_info$k),drop=FALSE]
    colnames(z) <- pc_cols
    as.data.frame(z)
  }
  vals_occ_pc <- transformar_pc(vals_occ_raw)
  vals_bg_pc <- transformar_pc(vals_bg_raw)
  check(identical(names(vals_occ_pc), names(vals_bg_pc)),
        paste(id, "orden de componentes PCA no coincide"))
  check(all(stats::complete.cases(vals_occ_pc)), paste(id, "PC originales de presencia incompletas"))
  check(all(stats::complete.cases(vals_bg_pc)), paste(id, "PC de background incompletas"))
  pc_raster_occ <- extract_vals(pc_rasters, xy_use)
  delta_pc <- abs(as.matrix(pc_raster_occ) - as.matrix(vals_occ_pc))
  diag_pca <- data.frame(
    ID_ESPECIE=id, LONGITUD=xy_use[,1], LATITUD=xy_use[,2],
    PC_RASTER_COMPLETAS=stats::complete.cases(pc_raster_occ),
    DELTA_MAX_PC=apply(delta_pc, 1, function(z) if (any(!is.finite(z))) NA_real_ else max(z)),
    FUENTE_CALIBRACION="BIO_ORIGINALES_SWD", stringsAsFactors=FALSE)
  AUD$diagnostico_pca <- diag_pca
  rm(pc_raster_occ, delta_pc)
  occ_xy <- data.frame(longitude = xy_use[, 1], latitude = xy_use[, 2])
  bg_df <- data.frame(longitude = bg_xy[, 1], latitude = bg_xy[, 2])
  cv_info <- crear_particiones_muscarella(occ_xy, bg_df, id)
  cv_espacial <- validacion_pca_unico(id, vals_occ_pc, vals_bg_pc, pca_info,
                                     cv_info, FC, RM)
  occs_swd <- data.frame(occ_xy, vals_occ_pc, check.names=FALSE)
  bg_swd <- data.frame(bg_df, vals_bg_pc, check.names=FALSE)
  check(identical(names(occs_swd), names(bg_swd)),
        "SWD: columnas de presencias y background difieren")
  check(nrow(occs_swd)==length(cv_info$user_grp$occs.grp) &&
        nrow(bg_swd)==length(cv_info$user_grp$bg.grp),
        "SWD: la dimension de folds no coincide")
  e <- ENMeval::ENMevaluate(
    occs = occs_swd,
    envs = NULL,
    bg = bg_swd,
    algorithm = "maxnet",
    partitions = "none",  # Modelos finales, no repetir validacion con PCA global
    tune.args = list(fc = FC, rm = RM),
    raster.preds = FALSE,
    parallel = FALSE,
    quiet = FALSE
  )
  met <- as.data.frame(e@results)
  check(nrow(met) == 55L && !anyDuplicated(met[c("fc", "rm")]), "Se requieren 55 configuraciones unicas")
  columnas_cv <- c("auc.train","auc.val.avg","auc.val.sd",
                   "auc.diff.avg","auc.diff.sd","or.10p.avg","or.10p.sd")
  for (nm in intersect(columnas_cv,names(met)))
    met[[paste0("ENMEVAL_GLOBAL_",nm)]] <- met[[nm]]
  clave_modelo <- function(f,r) paste(as.character(f),
                                     sprintf("%.8f",as.numeric(r)),sep="|")
  pos_cv <- match(clave_modelo(met$fc,met$rm),
                  clave_modelo(cv_espacial$fc,cv_espacial$rm))
  check(!anyNA(pos_cv) && !anyDuplicated(pos_cv),
        "No coincide grilla FC/RM entre CV espacial y ENMeval")
  for (nm in intersect(columnas_cv,names(cv_espacial)))
    met[[nm]] <- cv_espacial[[nm]][pos_cv]
  columnas_estado_cv <- c("FOLDS_VALIDOS", "CV_COMPLETA", "ESTADO_CV")
  check(all(columnas_estado_cv %in% names(cv_espacial)),
        paste(id, "CV espacial no contiene controles de completitud"))
  for (nm in columnas_estado_cv)
    met[[nm]] <- cv_espacial[[nm]][pos_cv]
  met$CV_COMPLETA <- as.logical(met$CV_COMPLETA)
  check(length(met$CV_COMPLETA) == nrow(met) &&
        !anyNA(met$CV_COMPLETA) &&
        all(met$FOLDS_VALIDOS >= 0 & met$FOLDS_VALIDOS <= BLOCK_K),
        paste(id, "CV: columnas de completitud invalidas"))
  logg(id, " candidatos CV completos=", sum(met$CV_COMPLETA),
       "/", nrow(met), " | folds previstos=", BLOCK_K)
  met$METODO_CV <- "PCA_UNICO_OCURRENCIAS_ACEPTADAS_PREVIO_A_PARTICIONES"
  met$TIPO_AUC_VALIDACION <- "BG_EVALUACION_DEL_FOLD_SOLO"
  met$TIPO_AUC_ENTRENAMIENTO <- "BG_ENTRENAMIENTO_DEL_FOLD_SOLO"
  metricas_originales <- names(met)
  met$ORDEN_MODELO <- seq_len(nrow(met))
  check("AICc" %in% names(met) && any(is.finite(met$AICc)),
        paste(id, "AICc no disponible; se suspende seleccion (sin fallback AUC)"))
  met$DELTA_AICc <- met$AICc - min(met$AICc[is.finite(met$AICc)])
  om <- as.numeric(met$or.10p.avg)
  av <- as.numeric(met$auc.val.avg)
  valido <- is.finite(av) & is.finite(om) & met$CV_COMPLETA
  check(any(valido), "Ningun modelo con validacion completa")
  grupo <- which(valido)
  orden <- order(-av[grupo], om[grupo], met$AICc[grupo], grupo, na.last=TRUE)
  ix <- grupo[orden[1]]
  criterio <- "AUC_CV_MAX"
  # SP001: empate histórico LQ/LQH RM=10 en AUC, OR10 y AICc.
  if (id=="SP001") {
    j <- which(met$fc=="LQH" & met$rm==10)
    if (length(j)==1L && valido[j] && abs(av[j]-av[ix])<=1e-12 &&
        abs(om[j]-om[ix])<=1e-12 && abs(met$AICc[j]-met$AICc[ix])<=1e-8) {
      ix <- j
      criterio <- "AUC_CV_MAX_EMPATE_HISTORICO"
    }
  }
  validar_elegido(id,met,ix)
  met$EVALUABLE <- valido
  met$CUMPLE_OMISION_010 <- valido & om <= 0.10 # solo diagnostico
  met$PRIORIDAD_A1 <- ifelse(valido, "OTROS_EVALUABLES", "NO_EVALUABLE")
  met$PRIORIDAD_A1[ix] <- "SELECCIONADO_MAX_AUC"
  met$RANGO_PRIORIDAD <- NA_integer_
  prioridad <- c(ix,setdiff(grupo[orden],ix))
  met$RANGO_PRIORIDAD[prioridad] <- seq_along(prioridad)
  met$SELECCION <- ifelse(seq_len(nrow(met)) == ix, "SELECCIONADO_MAX_AUC", "OTRO_CANDIDATO")
  check(abs(av[ix]-max(av[valido]))<=1e-12,"Selección no corresponde al máximo AUC CV")
  check(length(e@models) == nrow(met), paste(id, "cantidad de modelos y filas no coincide"))
  check(all(vapply(e@models, function(z) !is.null(z), logical(1))),
        paste(id, "se detectaron modelos candidatos sin ajuste; no se omitiran silenciosamente"))
  detalle <- met
  detalle$ID_ESPECIE <- id
  detalle$ESPECIE <- sp
  detalle$N_PRESENCIAS_MODELO <- nrow(occ_xy)
  detalle$N_BACKGROUND <- nrow(bg_df)
  detalle$N_PC <- pca_info$k
  detalle$VAR_ACUM_PCA <- pca_info$acum[pca_info$k]
  detalle$PCA_ORIGEN <- pca_info$origen
  detalle$METODO_AICc <- "SWD_BACKGROUND_MUESTREADO"
  detalle$METODO_PCA_VALIDACION <- "PCA_UNICO_OCURRENCIAS_ACEPTADAS_PREVIO_A_PARTICIONES"
  detalle$TAMANO_BLOQUE_M <- NA_real_
  detalle$PARTICIONES_K <- BLOCK_K
  detalle$METODO_PARTICION <- "MUSCARELLA_GET_BLOCK_LAT_LON"
  detalle$MAPA_CANDIDATO <- NA_character_
  detalle$THR_OM10_CANDIDATO <- NA_real_
  detalle$RASTER_CONTINUO <- NA_character_
  detalle <- detalle[, c("ID_ESPECIE", "ESPECIE", setdiff(names(detalle), c("ID_ESPECIE", "ESPECIE"))), drop = FALSE]
  logg(id, " modelo seleccionado=", ix, " | criterio=", criterio,
       " | AUC_CV=", round(av[ix], 4), " | omision_CV=", round(om[ix], 4),
       " | AICc=", round(met$AICc[ix], 2))
  rds_path <- file.path(DIR_RDS, paste0(id, "_MOD.rds"))
  out_rds <- list(
    ID_ESPECIE = id,
    ESPECIE = sp,
    fecha = as.character(Sys.time()),
    version_script = "3MOD_A1_2026-12-22_R2",
    config = list(seed = SEED, fc = FC, rm = RM, background = N_BACKGROUND,
                  pca_var_explicada = PCA_VAR_EXPLICADA, particiones = paste0("ENMeval_get.block_lat_lon_k", BLOCK_K),
                  tamano_bloque_m = NA_real_, orientacion = "lat_lon",
                  pca_origen = "ocurrencias_aceptadas", modo_ENMeval="SWD_BIO_ORIGINALES",
                  evaluacion_independiente = "PCA_unico_PRES_todas_previo_CV",
                  AICc_referencia="background_muestreado_10000"),
    rutas = list(decisiones = normalizePath(DECISIONES), manifiesto = normalizePath(ENTRADA),
                 gpkg_m = normalizePath(gpkg), bio = rutas),
    n = list(presencias_candidatas = nrow(apt), presencias_modelo = nrow(occ_xy),
             background = nrow(bg_df), celdas_validas = valid_cells),
    pca = list(origen = pca_info$origen, n_ocurrencias_ajuste = pca_info$n_ajuste,
               variables_originales = pca_info$vars, n_componentes = pca_info$k,
               proporcion = pca_info$prop, acumulada = pca_info$acum,
               center = pca_info$pca$center, scale = pca_info$pca$scale,
               rotation = pca_info$pca$rotation[, seq_len(pca_info$k), drop = FALSE]),
    particiones_geograficas = cv_info$resumen,
    autocorrelacion_pc_m = NULL,
    metodo_particiones = AUD$autocorrelacion,
    evaluacion = NULL, mejor_indice = ix, criterio = criterio,
    ruta_validacion_espacial=RESUMEN_XLSX,
    modelo = e@models[[ix]], modelos_candidatos = e@models,
    presencias = occ_xy, background_xy = bg_df, variables_modelo = names(pc_rasters)
  )
  pca_png <- file.path(DIR_MAP, paste0(id, "_PCA.png"))
  grDevices::png(pca_png, width = 1500, height = 900, res = 150)
  tryCatch({
    pcent <- 100 * pca_info$prop
    acum <- 100 * pca_info$acum
    k <- pca_info$k
    xx <- seq_along(pcent)
    graphics::plot(xx, pcent, type = "h", lwd = 9, col = ifelse(xx <= k, "darkgreen", "gray70"),
                   ylim = c(0, 100), xaxt = "n", xlab = "Componente principal",
                   ylab = "Varianza explicada (%)", main = paste(sp, "| PCA y componentes retenidos"))
    graphics::axis(1, at = xx, labels = paste0("PC", xx), las = 2, cex.axis = .75)
    graphics::lines(xx, acum, type = "b", pch = 19, col = "steelblue4", lwd = 2)
    graphics::abline(h = 95, col = "firebrick3", lty = 2, lwd = 2)
    graphics::abline(v = k + .5, col = "darkgreen", lty = 3, lwd = 2)
    graphics::legend("bottomright", legend = c("PC retenidas (barra)", "Varianza acumulada", "95%", "Ultimo PC retenido"),
                     col = c("darkgreen", "steelblue4", "firebrick3", "darkgreen"),
                     lty = c(1, 1, 2, 3), lwd = c(7, 2, 2, 2), bty = "n")
    graphics::mtext(sprintf("PC utilizadas: 1-%d  |  acumulada %.2f%%", k, acum[k]), side = 3, line = .2, cex = .8)
  }, finally = grDevices::dev.off())
  pc_m <- terra::mask(pc_rasters,m,filename=file.path(tmp_sp,paste0(id,"_PC_M.tif")),
    overwrite=TRUE,wopt=list(gdal=c("COMPRESS=LZW","TILED=YES")))
  thr_best <- NA_real_; map_best <- NA_character_
  for (j in seq_len(nrow(met))) {
    fc_j <- as.character(met$fc[j]); rm_j <- as.character(met$rm[j])
    tag <- paste0("MODELO_",sprintf("%02d",j),"_FC_",fc_j,"_RM_",gsub("\\.","p",rm_j))
    suit_pres <- as.numeric(stats::predict(e@models[[j]],newdata=vals_occ_pc,type="cloglog"))
    check(length(suit_pres)==nrow(occ_xy) && all(is.finite(suit_pres)),paste(id,"predicción SWD inválida",j))
    thr_j <- as.numeric(stats::quantile(suit_pres,.10,na.rm=TRUE))
    detalle$THR_OM10_CANDIDATO[j] <- thr_j
    if (j==ix) thr_best <- thr_j
    if (!MAPAS_CANDIDATOS && j!=ix) next
    destino <- file.path(DIR_MAP_CAND,paste0(id,"_",tag,".png"))
    pj <- terra::predict(pc_m,e@models[[j]],fun=pred_fun,na.rm=TRUE,
      filename=file.path(tmp_sp,paste0(tag,".tif")),overwrite=TRUE,
      wopt=list(gdal=c("COMPRESS=LZW","TILED=YES")))
    plot_two_panel(destino,sp,paste0("Modelo ",j," | FC=",fc_j," | RM=",rm_j),
      m_sf,occ_xy,pj,pj>=thr_j)
    check(file.exists(destino) && file.info(destino)$size>0,paste("Falta mapa",j))
    detalle$MAPA_CANDIDATO[j] <- destino
    if (j==ix) map_best <- destino
    rm(pj); invisible(gc(verbose=FALSE))
  }
  validar_elegido(id,met,ix,thr_best)
  if (MAPAS_CANDIDATOS) check(all(file.exists(detalle$MAPA_CANDIDATO)),"Faltan mapas de candidatos")
  check(is.finite(thr_best),"No se obtuvo T10 del modelo priorizado")
  detalle$T10 <- detalle$THR_OM10_CANDIDATO # alias compatible con MACRO/MOP
  logg(id," T10 calculado para los 55 candidatos; mapas generados en M: ",
       sum(file.exists(as.character(detalle$MAPA_CANDIDATO))))
  check(all(metricas_originales %in% names(detalle)),
        "Se perdieron metricas originales de ENMeval al generar RESUMEN_MOD")
  check(nrow(detalle) == length(e@models),
        "RESUMEN_MOD debe incluir todas las combinaciones calibradas")
  out_rds$evaluacion <- detalle
  out_rds$t10_candidatos <- as.numeric(detalle$THR_OM10_CANDIDATO)
  out_rds$t10_seleccionado <- thr_best
  saveRDS(out_rds,rds_path,compress="gzip")
  rm(out_rds)
  logg(id," RDS con 55 modelos y umbrales guardado: ",rds_path)
  escribir_excel(RESUMEN_XLSX,list(MODELOS=detalle,
    VALIDACION_4_FOLDS=AUD$validacion_folds))
  pca_var <- data.frame(COMPONENTE=paste0("PC",seq_along(pca_info$prop)),
      VARIANZA_PROP=pca_info$prop, VARIANZA_ACUM=pca_info$acum,
      RETENIDA=seq_along(pca_info$prop)<=pca_info$k)
  pca_cargas <- data.frame(VARIABLE_BIO=rownames(pca_info$pca$rotation),
      pca_info$pca$rotation, check.names=FALSE)
  pca_escala <- data.frame(VARIABLE_BIO=pca_info$vars,
      CENTRO=as.numeric(pca_info$pca$center[pca_info$vars]),
      ESCALA=as.numeric(pca_info$pca$scale[pca_info$vars]))
  escribir_excel(PCA_XLSX,list(VARIANZA=pca_var,CARGAS=pca_cargas,
                             CENTRADO_ESCALADO=pca_escala))
  escribir_excel(BLOQUES_XLSX,list(METODO_PARTICIONES=AUD$autocorrelacion,
      RESUMEN_BLOQUES=AUD$diagnostico_bloques,
      ASIGNACIONES=AUD$asignaciones,
      BIO_ORIGINAL=AUD$auditoria_bio,
      PCA_RASTER_CONTROL=AUD$diagnostico_pca))
  check(is.finite(thr_best), paste(id, "T10 del modelo priorizado invalido"))
  modelo_final <- e@models[[ix]]
  rm(e)
  invisible(gc(verbose=FALSE))
  diagnostico_mop <- proyectar_colombia_y_mop(id,bio,pc_m,modelo_final,pca_info,thr_best)
  productos <- finalizar_productos_nacionales(id,sp,diagnostico_mop$RASTER_CONTINUO_COLOMBIA,
    occ_xy,thr_best)
  rm(pc_rasters,pc_m); invisible(gc(verbose=FALSE))
  unlink(DIR_PC,recursive=TRUE,force=TRUE)
  metrica <- function(n) if (n %in% names(met)) met[[n]][ix] else NA_real_
  data.frame(
    ID_ESPECIE = id,
    ESPECIE = sp,
    N_CANDIDATAS_M = nrow(apt),
    N_PRESENCIAS_MODELO = nrow(occ_xy),
    N_BACKGROUND = nrow(bg_df),
    N_CELDAS_VALIDAS = valid_cells,
    VARIABLES_ORIGINALES_PCA = paste(pca_info$vars, collapse = ";"),
    PCA_ORIGEN = pca_info$origen,
    METODO_AICc = "SWD_BACKGROUND_MUESTREADO",
    TAMANO_BLOQUE_M = NA_real_,
    PARTICIONES_K = BLOCK_K,
    METODO_PARTICION = "MUSCARELLA_GET_BLOCK_LAT_LON",
    N_PC = pca_info$k,
    VAR_ACUM_PCA = round(pca_info$acum[pca_info$k], 6),
    MODELOS_EVALUADOS = nrow(met),
    MEJOR_MODELO = ix,
    CRITERIO = criterio,
    AICc = metrica("AICc"),
    DELTA_AICc = metrica("DELTA_AICc"),
    AUC_TRAINING = metrica("auc.train"),
    AUC_TRAINING_FINAL_ENMEVAL = metrica("ENMEVAL_GLOBAL_auc.train"),
    AUC_VALIDACION = metrica("auc.val.avg"),
    AUC_DIFERENCIA = metrica("auc.diff.avg"),
    NCOEF = metrica("ncoef"),
    OMISION_10P = metrica("or.10p.avg"),
    THR_OM10 = as.numeric(thr_best),
    RDS = rds_path,
    MAPA = map_best,
    RASTER_COLOMBIA = diagnostico_mop$RASTER_CONTINUO_COLOMBIA,
    RASTER_MOP_BASICO = diagnostico_mop$RASTER_MOP_BASICO,
    MAPA_FINAL_PNG = productos$figura,
    RASTER_UPRA = productos$upra,
    TABLA_SOLAPAMIENTO_UPRA = productos$tabla,
    TABLA_SOMBRIO = NA_character_,
    PORC_CELDAS_MOP_ESTRICTO = diagnostico_mop$PORCENTAJE_CELDAS_ESTRICTAS,
    GRAFICO_PCA = pca_png,
    stringsAsFactors = FALSE
  )
}
resumen <- fit_sp(1L)
wb_final <- openxlsx::loadWorkbook(RESUMEN_XLSX)
hojas <- list(ESPECIE=resumen,EXTRAPOLACION=AUD$resumen_extrapolacion)
for (nm in names(hojas)) {
  openxlsx::addWorksheet(wb_final,nm)
  openxlsx::writeData(wb_final,nm,hojas[[nm]])
}
openxlsx::saveWorkbook(wb_final,RESUMEN_XLSX,overwrite=TRUE)
writeLines(c("MOD_CALIBRACION_PCA_GENERADA_PENDIENTE_AUDITORIA",ESPECIE_OBJETIVO,
  "Referencias históricas ODMAP: TRUE",paste("MD5 LIMPIO:",CONTRATO$h)),ESTADO)
logg("3MOD concluido: ",ESPECIE_OBJETIVO)
}
COINC_CACHE <- new.env(parent=emptyenv())
COINC_GEO <- new.env(parent=emptyenv())

validar_shp <- function(ruta) {
  componentes <- paste0(tools::file_path_sans_ext(ruta),c(".shp",".shx",".dbf",".prj"))
  faltantes <- componentes[!file.exists(componentes)]
  check(!length(faltantes),"Falta componente: ",paste(faltantes,collapse=", "))
}
leer_shape <- function(ruta, campos) {
  validar_shp(ruta)
  shp <- sf::st_read(ruta, quiet=TRUE, stringsAsFactors=FALSE)
  check(all(campos %in% names(shp)), "Atributos faltantes en ", ruta,
            ": ", paste(setdiff(campos, names(shp)), collapse=", "))
  check(!is.na(sf::st_crs(shp)), "Capa sin CRS: ", ruta)
  sf::st_transform(sf::st_make_valid(shp), 4326)
}

# Colombia continental y departamentos ----
geografia_coincidencia <- function() {
  if (exists("geo", envir=COINC_GEO, inherits=FALSE)) return(COINC_GEO$geo)
  col0 <- sf::st_transform(sf::st_make_valid(
    rnaturalearth::ne_countries(country="Colombia", scale=10, returnclass="sf")),4326)
  pol <- suppressWarnings(sf::st_cast(sf::st_geometry(col0),"POLYGON"))
  check(length(pol)>0, "No se obtuvo poligono colombiano")
  are <- as.numeric(sf::st_area(sf::st_transform(pol,6933)))
  colombia <- sf::st_sf(geometry=pol[which.max(are)])
  depto <- leer_shape(RUTA_DEPARTAMENTOS,c("DeCodigo","DeNombre"))
  depto <- depto[!sf::st_is_empty(depto),,drop=FALSE]
  cod <- trimws(as.character(depto$DeCodigo))
  nom <- trimws(as.character(depto$DeNombre))
  check(nrow(depto)>0 && all(!is.na(cod)&nzchar(cod)&!is.na(nom)&nzchar(nom)),
            "Departamentos sin geometria, codigo o nombre")
  codigos <- sort(unique(cod))
  nombres <- vapply(codigos,function(k) {
    n <- unique(nom[cod==k])
    check(length(n)==1L,"Nombres contradictorios para departamento ",k)
    n
  },character(1))
  depto$ZONA_ID <- match(cod,codigos)
  indice <- data.frame(ZONA_ID=seq_along(codigos),DeCodigo=codigos,
                       DeNombre=unname(nombres),stringsAsFactors=FALSE)
  COINC_GEO$geo <- list(colombia=colombia,depto=depto,indice=indice)
  COINC_GEO$geo
}
seleccion_y_t10 <- function(id, archivo_xlsx) {
  check(file.exists(archivo_xlsx),"Falta Excel: ",archivo_xlsx)
  d <- openxlsx::read.xlsx(archivo_xlsx,sheet="MODELOS",detectDates=FALSE)
  check(nrow(d)==55L && all(c("fc","rm","SELECCION") %in% names(d)),
            id,": se requieren 55 configuraciones, fc, rm y SELECCION")
  fc <- toupper(as.character(d$fc)); rm <- suppressWarnings(as.numeric(d$rm))
  espera <- expand.grid(fc=FC,rm=RM,stringsAsFactors=FALSE)
  llave <- paste(fc,rm,sep=":")
  check(!anyDuplicated(llave) && setequal(llave,paste(espera$fc,espera$rm,sep=":")),
            id,": la grilla FC/RM no es la definitiva de A1")
  j <- which(grepl("^SELECCIONADO",as.character(d$SELECCION)))
  check(length(j)==1L,id,": no hay un seleccionado unico")
  columnas <- intersect(c("T10","THR_OM10_CANDIDATO"),names(d))
  check(length(columnas)>0L,id,": falta T10 o THR_OM10_CANDIDATO")
  vals <- vapply(columnas,function(n) suppressWarnings(as.numeric(d[[n]][j])),numeric(1))
  check(all(is.finite(vals)) && all(vals>0 & vals<1) &&
              max(vals)-min(vals)<1e-10,id,": T10 invalido o inconsistente")
  nombre <- if ("ESPECIE" %in% names(d)) as.character(d$ESPECIE[j]) else
              unname(NOMBRES_ESPECIES[id])
  check(length(nombre)==1L && !is.na(nombre) && nzchar(nombre),
            id,": falta nombre de la especie")
  if ("ID_ESPECIE" %in% names(d))
    check(all(as.character(d$ID_ESPECIE)==id),id,": Excel de otra especie")
  if ("FOLDS_VALIDOS" %in% names(d)) check(as.integer(d$FOLDS_VALIDOS[j])==4L,
    id,": seleccionado sin cuatro folds válidos")
  validar_elegido(id,d,j,unname(vals[1]))
  list(t10=unname(vals[1]),fc=fc[j],rm=rm[j],indice=j,nombre=nombre)
}

upra_archivo <- function(id) file.path(DIR_MOD,id,"03_RASTER_PREDICCIONES","COLOMBIA",
  paste0(id,"_UPRA_A1_A2_A3.tif"))
leer_upra <- function(id,ref,reutilizar=TRUE) {
  f <- upra_archivo(id)
  if (reutilizar && file.exists(f)) {
    rr <- terra::rast(f)
    if (terra::compareGeom(rr,ref,stopOnError=FALSE)) return(rr)
  }
  if (exists("upra",COINC_GEO,inherits=FALSE) &&
      terra::compareGeom(COINC_GEO$upra,ref,stopOnError=FALSE)) {
    rr <- COINC_GEO$upra
    if (!reutilizar) terra::writeRaster(rr,f,overwrite=TRUE,wopt=list(gdal="COMPRESS=LZW"))
    return(rr)
  }
  check(file.exists(UPRA_SHP),"Falta UPRA: ",UPRA_SHP)
  ruta_upra <- UPRA_SHP
  v <- terra::vect(ruta_upra)
  campo <- names(v)[tolower(names(v)) == "aptitud"]
  check(length(campo) == 1L, "UPRA no tiene columna 'aptitud'")
  val <- as.character(terra::values(v)[[campo]])
  norm <- toupper(iconv(trimws(val), from="", to="ASCII//TRANSLIT"))
  codigo <- rep(NA_integer_, length(norm))
  codigo[grepl("(^A1$|ALTA)", norm)] <- 1L
  codigo[grepl("(^A2$|MEDIA)", norm)] <- 2L
  codigo[grepl("(^A3$|BAJA)", norm)] <- 3L
  check(any(!is.na(codigo)), "UPRA sin categorias A1/A2/A3")
  v$CAT_NUM <- codigo
  v <- v[!is.na(v$CAT_NUM), ]
  if (!terra::same.crs(v, ref)) v <- terra::project(v, terra::crs(ref))
  v <- terra::crop(v, terra::ext(ref))
  check(nrow(v)>0, "UPRA sin poligonos en el dominio de proyeccion")
  out <- ref * NA_real_
  for (k in c(3L, 2L, 1L)) {
    vk <- v[v$CAT_NUM == k, ]
    if (!nrow(vk)) next
    r <- terra::rasterize(vk, ref, field="CAT_NUM", touches=FALSE, background=NA)
    out <- terra::ifel(!is.na(r), r, out)
  }
  names(out) <- "UPRA_A1_A2_A3"
  COINC_GEO$upra <- out
  if (!reutilizar) terra::writeRaster(out,f,overwrite=TRUE,wopt=list(gdal="COMPRESS=LZW"))
  out
}

coinc_sum <- function(r) {
  v <- suppressWarnings(as.numeric(terra::global(r,"sum",na.rm=TRUE)[1,1]))
  if (is.na(v) || is.nan(v)) return(0)
  check(is.finite(v),"Suma raster no finita")
  v
}
coinc_zonal <- function(r, zonas, ids) {
  z <- terra::zonal(r,zonas,fun="sum",na.rm=TRUE)
  out <- numeric(length(ids))
  if (!is.null(z) && nrow(z)>0L) {
    zi <- as.numeric(z[[1]])
    vv <- as.numeric(z[[2]])
    check(!anyDuplicated(zi) && all(zi %in% ids),"Zonas desconocidas o duplicadas")
    vv[is.na(vv)] <- 0
    check(all(is.finite(vv)),"Superficie zonal no finita")
    out[match(zi,ids)] <- vv
  }
  out
}
coinc_pct <- function(n,d) if (d>0) 100*n/d else NA_real_

probar_zonal_coincidencia <- function() {
  r <- terra::rast(nrows=2,ncols=3,xmin=0,xmax=3,ymin=0,ymax=2,crs="EPSG:4326")
  terra::values(r) <- c(10,20,NA_real_,40,50,60)
  z <- r
  terra::values(z) <- c(1,1,2,2,0,0)
  test <- coinc_zonal(r,z,c(1,2,0,3))
  check(isTRUE(all.equal(as.numeric(test),c(30,40,110,0),tolerance=1e-10)),
    "Fallo prueba sintetica zonal (zonas incluidas, sin asignacion y sin coincidencia)")
  check(abs(sum(test)-coinc_sum(r))<1e-10,"Fallo balance sintetico nacional/zonal")
  invisible(TRUE)
}

# Coincidencia binaria con UPRA y balance zonal ----
calcular_coincidencia_final <- function(id,pred,upra,sel) {
  geo <- geografia_coincidencia()
  check(terra::nlyr(pred)==1L && terra::nlyr(upra)==1L,
             id,": se requiere prediccion y UPRA de una banda")
  check(nzchar(terra::crs(pred)) &&
            terra::compareGeom(pred,upra,stopOnError=FALSE),
             id,": UPRA y prediccion no comparten grilla")
  col_v <- terra::vect(geo$colombia)
  dept_v <- terra::vect(geo$depto)
  if (!terra::same.crs(col_v,pred)) col_v <- terra::project(col_v,terra::crs(pred))
  if (!terra::same.crs(dept_v,pred)) dept_v <- terra::project(dept_v,terra::crs(pred))
  pred_g <- terra::mask(pred,col_v,touches=TRUE)
  upra_g <- terra::mask(upra,col_v,touches=TRUE) # mascara original MACRO R3
  bin <- pred_g >= sel$t10
  apt <- !is.na(upra_g) & (upra_g==1L | upra_g==2L | upra_g==3L)
  buena <- !is.na(bin) & bin
  cc <- terra::ifel(apt & buena,upra_g,NA_real_)
  names(cc) <- "CATEGORIA_COINCIDENTE"
  if (exists("area",envir=COINC_GEO,inherits=FALSE) &&
      terra::compareGeom(COINC_GEO$area,pred,stopOnError=FALSE)) {
    area <- COINC_GEO$area
  } else {
    area <- terra::cellSize(pred,unit="ha",mask=FALSE)
    names(area) <- "AREA_HA"
    COINC_GEO$area <- area
  }
  sa <- function(mask) coinc_sum(terra::ifel(mask,area,NA_real_))
  idon_ha <- sa(buena)
  n_eval <- coinc_sum(terra::ifel(!is.na(pred_g),1,NA_real_))
  check(n_eval>0,id,": no hay celdas validas en Colombia continental")
  h_upra <- vapply(1:3,function(k) sa(upra_g==k),numeric(1))
  h_coinc <- vapply(1:3,function(k) sa(cc==k),numeric(1))
  h_upra <- c(h_upra,sum(h_upra)); h_coinc <- c(h_coinc,sum(h_coinc))
  nacional <- data.frame(ID_ESPECIE=id,ESPECIE=sel$nombre,MODELO=sel$indice,
    FC=sel$fc,RM=sel$rm,T10=sel$t10,CATEGORIA=c("Alta","Media","Baja","Total A1-A3"),
    CODIGO=c("A1","A2","A3","TOTAL"),
    AREA_IDONEA_MODELO_HA=idon_ha,AREA_IDONEA_MODELO_KM2=idon_ha/100,
    AREA_APTA_UPRA_HA=h_upra,AREA_APTA_UPRA_KM2=h_upra/100,
    COINCIDENCIA_HA=h_coinc,COINCIDENCIA_KM2=h_coinc/100,
    PORC_SOBRE_MODELO=vapply(h_coinc,coinc_pct,numeric(1),d=idon_ha),
    PORC_SOBRE_UPRA=mapply(coinc_pct,h_coinc,h_upra),stringsAsFactors=FALSE)
  total <- nacional[4,,drop=FALSE]
  if (exists("zonas",envir=COINC_GEO,inherits=FALSE) &&
      terra::compareGeom(COINC_GEO$zonas,pred,stopOnError=FALSE)) {
    zonas <- COINC_GEO$zonas
  } else {
    zonas <- terra::rasterize(dept_v,pred,field="ZONA_ID",touches=FALSE,background=0)
    zonas <- terra::ifel(is.na(zonas),0,zonas)
    names(zonas) <- "ZONA_ID"
    COINC_GEO$zonas <- zonas
  }
  idx <- rbind(geo$indice,data.frame(ZONA_ID=0L,DeCodigo="SIN_ASIGNACION",
                                    DeNombre="Sin asignacion departamental"))
  ids <- idx$ZONA_ID
  validas <- coinc_zonal(terra::ifel(!is.na(pred_g),1,NA_real_),zonas,ids)
  ha <- sapply(1:3,function(k)
    coinc_zonal(terra::ifel(cc==k,area,NA_real_),zonas,ids))
  ha <- matrix(ha,nrow=length(ids),ncol=3)
  dpto <- data.frame(ID_ESPECIE=id,ESPECIE=sel$nombre,FC=sel$fc,RM=sel$rm,
    T10=sel$t10,DeCodigo=idx$DeCodigo,DeNombre=idx$DeNombre,
    CELDAS_VALIDAS_G=validas,
    COINCIDENCIA_HA=rowSums(ha),COINCIDENCIA_KM2=rowSums(ha)/100,
    A1_HA=ha[,1],A1_KM2=ha[,1]/100,A2_HA=ha[,2],A2_KM2=ha[,2]/100,
    A3_HA=ha[,3],A3_KM2=ha[,3]/100,stringsAsFactors=FALSE)
  dpto$ESTADO <- ifelse(dpto$CELDAS_VALIDAS_G==0,"SIN_CELDAS_VALIDAS_G",
                       ifelse(dpto$COINCIDENCIA_HA>0,"CON_COINCIDENCIA","SIN_COINCIDENCIA"))
  sin <- idx$ZONA_ID==0L
  asignado <- c(colSums(ha[!sin,,drop=FALSE]),sum(ha[!sin,,drop=FALSE]))
  residual <- c(colSums(ha[sin,,drop=FALSE]),sum(ha[sin,,drop=FALSE]))
  diferencias <- nacional$COINCIDENCIA_HA-asignado-residual
  tolerancia <- pmax(1e-5,abs(nacional$COINCIDENCIA_HA)*1e-9)
  control <- data.frame(ID_ESPECIE=id,ESPECIE=sel$nombre,CODIGO=nacional$CODIGO,
    NACIONAL_HA=nacional$COINCIDENCIA_HA,NACIONAL_KM2=nacional$COINCIDENCIA_KM2,
    DEPARTAMENTOS_HA=asignado,DEPARTAMENTOS_KM2=asignado/100,
    SIN_ASIGNACION_HA=residual,SIN_ASIGNACION_KM2=residual/100,
    DIFERENCIA_BALANCE_HA=diferencias,
    TOLERANCIA_NUMERICA_HA=tolerancia,
    BALANCE_OK=abs(diferencias)<=tolerancia,stringsAsFactors=FALSE)
  check(all(control$BALANCE_OK),id,": no concilian superficies nacionales y departamentales")
  check(abs(sum(validas)-n_eval)<.5,id,": no concilian celdas validas por departamento")
  if (any(residual>0))
    warning(id,": hay coincidencia fuera de la cobertura departamental; ",
            "se reporta SIN_ASIGNACION, no se inventa un departamento",call.=FALSE)
  dpto <- dpto[!sin | dpto$CELDAS_VALIDAS_G>0 | dpto$COINCIDENCIA_HA>0,,drop=FALSE]
  ref <- REF[match(id,REF$ID),,drop=FALSE]
  historico <- data.frame(ID_ESPECIE=id,INDICADOR=c("IDONEIDAD","APTITUD_UPRA","COINCIDENCIA"),
    HISTORICO_KM2=c(ref$IDONEA_KM2,ref$UPRA_KM2,ref$COINC_KM2),
    REPRODUCIDO_KM2=c(idon_ha,total$AREA_APTA_UPRA_HA,total$COINCIDENCIA_HA)/100)
  historico$DIF_KM2 <- historico$REPRODUCIDO_KM2-historico$HISTORICO_KM2
  historico$COINCIDE_001_KM2 <- abs(historico$DIF_KM2)<=.01
  if (!all(historico$COINCIDE_001_KM2)) message(id," | revisar diferencias de superficies vs ODMAP")
  metodo <- data.frame(ASPECTO=c("Modelo","Idoneidad","Coincidencia","Dominio",
    "Area","Departamento","Sin asignacion","Denominadores","MOP","Precision"),
    DESCRIPCION=c("Modelo seleccionado en MODELOS; se conserva FC, RM y T10",
    "Cloglog >= T10; celdas sin prediccion no son coincidencia",
    "Interseccion SDM binario y UPRA A1 alta, A2 media, A3 baja",
    "Poligono principal de Colombia continental Natural Earth 1:10m (mascara MACRO R3; toca celda)",
    "Area geodesica de la celda en ha; km2 = ha/100",
    "Asignacion unica por centro de celda, sin remuestrear ni duplicar superficies",
    "Coincidencia sin cobertura administrativa informada aparte en el balance",
    "Porcentaje sobre idoneidad total o sobre aptitud UPRA en Colombia continental; este ultimo incluye aptitud incluso donde no hay prediccion",
    "No se aplica una mascara MOP a la coincidencia",
    "Aproximacion raster a resolucion climatica; no interseccion vectorial exacta"),
    stringsAsFactors=FALSE)
  base <- if (SOLO_MACRO_FINAL) file.path(DIR_FINAL,id) else file.path(DIR_MOD,id)
  dir_co <- if (SOLO_MACRO_FINAL) base else file.path(base,"03_RASTER_PREDICCIONES","COLOMBIA")
  dir.create(dir_co,recursive=TRUE,showWarnings=FALSE)
  ruta_cc <- file.path(dir_co,paste0(id,"_COINCIDENCIA_A1_A2_A3.tif"))
  terra::writeRaster(cc,ruta_cc,overwrite=TRUE,
    wopt=list(datatype="INT1U",NAflag=255,gdal=c("COMPRESS=LZW","TILED=YES")))
  xlsx <- file.path(base,"COINCIDENCIA_UPRA.xlsx")
  openxlsx::write.xlsx(list(COINCIDENCIA=nacional,DEPARTAMENTOS=dpto,
    CONTROL_BALANCE=control,CONTROL_HISTORICO=historico,METODO=metodo),xlsx,overwrite=TRUE)
  check(all(file.exists(c(xlsx,ruta_cc))) && all(file.info(c(xlsx,ruta_cc))$size>0),
    id,": no se generaron productos de coincidencia")
  res <- list(nacional=nacional,departamentos=dpto,control=control,historico=historico,metodo=metodo,
              ruta_cc=ruta_cc,xlsx=xlsx,sel=sel)
  assign(id,res,envir=COINC_CACHE)
  message(id," | coincidencia continental: ",round(total$COINCIDENCIA_KM2,3),
          " km2; balance departamental OK")
  res
}

leer_modelo_final <- function(id) {
  base <- file.path(DIR_MOD,id)
  ar <- file.path(base,"01_MODELOS",paste0(id,"_MOD.rds"))
  ex <- file.path(base,"RESUMEN_MOD.xlsx")
  tif <- file.path(base,"03_RASTER_PREDICCIONES","COLOMBIA",paste0(id,"_COLOMBIA_cloglog.tif"))
  for (f in c(ar,ex,tif)) check(file.exists(f),"Falta archivo: ",f)
  obj <- readRDS(ar)
  sel <- seleccion_y_t10(id,ex)
  check(length(obj$mejor_indice)==1L && obj$mejor_indice==sel$indice &&
        length(obj$modelos_candidatos)==55L,id,": RDS no coincide con las 55 configuraciones y selección")
  if (!is.null(obj$ID_ESPECIE))
    check(identical(as.character(obj$ID_ESPECIE),id),id,": RDS de otra especie")
  if (!is.null(obj$t10_seleccionado))
    check(is.finite(obj$t10_seleccionado) && abs(obj$t10_seleccionado-sel$t10)<1e-10,
      id,": T10 RDS/Excel distinto")
  list(obj=obj,sel=sel,tif=tif)
}

cargar_productos_macro <- function(id) {
  x <- leer_modelo_final(id)
  obj <- x$obj; sel <- x$sel
  if (exists(id,envir=COINC_CACHE,inherits=FALSE)) {
    res <- get(id,envir=COINC_CACHE,inherits=FALSE)
    check(res$sel$indice==sel$indice && abs(res$sel$t10-sel$t10)<1e-10,
      id,": cambio la seleccion durante la corrida")
  } else {
    pred <- terra::rast(x$tif)
    upra <- leer_upra(id,pred)
    res <- calcular_coincidencia_final(id,pred,upra,sel)
  }
  pts <- obj$presencias
  check(is.data.frame(pts) && all(c("longitude","latitude") %in% names(pts)),
            id,": faltan longitude/latitude en presencias")
  pts <- pts[,c("longitude","latitude"),drop=FALSE]
  pts$longitude <- suppressWarnings(as.numeric(as.character(pts$longitude)))
  pts$latitude <- suppressWarnings(as.numeric(as.character(pts$latitude)))
  pts <- pts[is.finite(pts$longitude)&is.finite(pts$latitude),,drop=FALSE]
  if (nrow(pts)>0L) {
    sfpts <- sf::st_as_sf(pts,coords=c("longitude","latitude"),crs=4326)
    pts <- pts[lengths(sf::st_intersects(sfpts,geografia_coincidencia()$colombia))>0,,drop=FALSE]
  }
  list(id=id,nombre=sel$nombre,fc=sel$fc,rm=sel$rm,t10=sel$t10,
       res=res,pts=pts)
}

# MACRO R3: composición y simbología originales ----
generar_macro_verde <- function(datos, SALIDA) {
  geo <- geografia_coincidencia()
  colombia <- geo$colombia
  depto <- geo$depto
  BB <- sf::st_bbox(colombia)
  XLIM <- c(min(as.numeric(BB["xmin"])-.25,-79.1),max(as.numeric(BB["xmax"])+.25,-65.5))
  YLIM <- as.numeric(BB[c("ymin","ymax")])+c(-.35,.35)
  LETRAS <- c("a)","b)","c)")
  COL_COINC <- "#8FC9A3"
  COL_OCURRENCIAS <- "#6A3D9A"
  COL_DEPARTAMENTOS <- "#C2C0BC"
  check(identical(names(datos),ESPECIES_MACRO),"Orden de paneles MACRO incorrecto")
  for (i in seq_along(datos)) {
    r <- terra::rast(datos[[i]]$res$ruta_cc)
    if (tail(datos[[i]]$res$nacional$COINCIDENCIA_HA,1)>0) {
      b <- terra::ifel(!is.na(r),1L,NA_real_)
      p <- terra::as.polygons(b,dissolve=TRUE,na.rm=TRUE,values=TRUE)
      check(nrow(p)>0L,datos[[i]]$id,": coincidencia positiva sin poligono")
      datos[[i]]$poly_coinc <- sf::st_transform(sf::st_make_valid(sf::st_as_sf(p)),4326)
    } else datos[[i]]["poly_coinc"] <- list(NULL)
  }
  marco <- function(i) {
    graphics::text(XLIM[1]+.25, YLIM[2]-.35, LETRAS[i], adj=c(0,1), cex=(1.42 + 1/12))
    if (i != 1L) return(invisible(NULL))
    top <- YLIM[2]-.04; left <- XLIM[1]+.02
    graphics::segments(left, top, XLIM[2]-.12, top, lwd=.95, xpd=NA)
    graphics::segments(left, top, left, YLIM[1]+.1, lwd=.95, xpd=NA)
    for (x in c(-78,-72,-66)) if (x >= left && x <= XLIM[2]) {
      graphics::segments(x, top, x, top+.24, lwd=.9, xpd=NA)
      graphics::text(x, top+.37, paste0(abs(x), "° O"), cex=(.92 + 1/12), xpd=NA)
    }
    for (y in c(0,6,12)) if (y >= YLIM[1] && y <= top) {
      graphics::segments(left-.15, y, left, y, lwd=.9, xpd=NA)
      graphics::text(left-.24, y, paste0(y, "°", if(y>0) " N" else ""), adj=1, cex=(.92 + 1/12), xpd=NA)
    }
    lon0 <- XLIM[1]+.8; lat0 <- YLIM[1]+.68
    dist_km <- function(delta) {
      p <- sf::st_sfc(sf::st_point(c(lon0,lat0)), sf::st_point(c(lon0+delta,lat0)), crs=4326)
      as.numeric(sf::st_distance(p[1], p[2]))/1000
    }
    dx <- uniroot(function(d) dist_km(d)-500, c(3,7))$root
    dy <- .18
    graphics::rect(lon0, lat0, lon0+dx/2, lat0+dy, col="black", border="black")
    graphics::rect(lon0+dx/2, lat0, lon0+dx, lat0+dy, col="white", border="black")
    graphics::text(lon0+c(0,dx/2,dx), rep(lat0+dy+.18,3), c("0","250","500 km"), cex=(.88 + 1/12))
  }
  ANCHO_PX <- 4800
  ALTO_ORIGINAL_PX <- 2550
  ALTO_PX <- 2150
  DPI <- 300
  y_comp <- function(y) (y * ALTO_ORIGINAL_PX - (ALTO_ORIGINAL_PX - ALTO_PX)) / ALTO_PX
  dibujar_coincidencia <- function() {
    op <- graphics::par(no.readonly=TRUE)
    on.exit(graphics::par(op), add=TRUE)
    limite_x <- matrix(c(.037,.350,.358,.671,.679,.992), ncol=2, byrow=TRUE)
    for (i in seq_along(datos)) {
      graphics::par(fig=c(limite_x[i,1], limite_x[i,2], y_comp(.218), y_comp(.965)),
                    mar=c(0,0,0,0), new=(i>1), xaxs="i", yaxs="i")
      graphics::plot.new()
      graphics::plot.window(xlim=XLIM, ylim=YLIM, asp=1)
      p <- datos[[i]]$poly_coinc
      if (!is.null(p) && nrow(p) > 0L) {
        graphics::plot(sf::st_geometry(p), add=TRUE, col=COL_COINC, border=NA)
      }
      graphics::plot(sf::st_geometry(depto), add=TRUE, col=NA,
                     border=COL_DEPARTAMENTOS, lwd=.52)
      graphics::plot(sf::st_geometry(colombia), add=TRUE, col=NA,
                     border="black", lwd=1.12)
      if (nrow(datos[[i]]$pts) > 0L) {
        graphics::points(datos[[i]]$pts$longitude, datos[[i]]$pts$latitude,
                         pch=21, bg=NA, col=COL_OCURRENCIAS, lwd=.85, cex=.72)
      }
      marco(i)
    }
    graphics::par(fig=c(0,1,0,1), mar=c(0,0,0,0), new=TRUE)
    graphics::plot.new()
    graphics::plot.window(xlim=c(0,1), ylim=c(0,1))
    graphics::polygon(c(.916,.909,.916,.923), y_comp(c(.878,.849,.862,.849)),
                      col="black", border="black")
    graphics::text(.916, y_comp(.889), "N", cex=(1.02 + 1/12))
    ys <- y_comp(.194)
    dy_leyenda <- .009 * ALTO_ORIGINAL_PX / ALTO_PX
    graphics::points(.21, ys, pch=21, bg=NA, col=COL_OCURRENCIAS,
                     lwd=.95, cex=1.14)
    graphics::text(.227, ys, "Ocurrencias", adj=c(0,.5), cex=(.9 + 1/12))
    graphics::rect(.385, ys-dy_leyenda, .405, ys+dy_leyenda, col=COL_COINC, border=NA)
    graphics::text(.417, ys, "Coincidencia entre idoneidad ambiental y aptitud cacaotera",
                   adj=c(0,.5), cex=(.9 + 1/12))
  }
  base_salida <- file.path(SALIDA, "MACROMAPA_COINCIDENCIA_VERDE_R3")
  grDevices::png(paste0(base_salida, ".png"), width=ANCHO_PX, height=ALTO_PX,
                 res=DPI, pointsize=12, bg="white")
  tryCatch(dibujar_coincidencia(), finally=grDevices::dev.off())
  grDevices::pdf(paste0(base_salida, ".pdf"), width=ANCHO_PX/DPI, height=ALTO_PX/DPI,
                 pointsize=12, bg="white", useDingbats=FALSE)
  tryCatch(dibujar_coincidencia(), finally=grDevices::dev.off())
  for (ext in c(".png", ".pdf")) {
    f <- paste0(base_salida, ext)
    check(file.exists(f) && file.info(f)$size > 0, "No se genero: ", f)
  }
  invisible(base_salida)
}

# Tablas y figura final de tres especies ----
consolidar_productos_finales <- function(ids) {
  datos <- lapply(ids,cargar_productos_macro)
  names(datos) <- ids
  salida <- DIR_FINAL
  dir.create(salida,recursive=TRUE,showWarnings=FALSE)
  apilar <- function(k) do.call(rbind,lapply(datos,function(z) z$res[[k]]))
  nac <- apilar("nacional"); dep <- apilar("departamentos"); control <- apilar("control")
  hist <- apilar("historico")
  metodo <- datos[[1]]$res$metodo
  meta <- do.call(rbind,lapply(datos,function(d) data.frame(ID_ESPECIE=d$id,
    ESPECIE=d$nombre,FC=d$fc,RM=d$rm,T10=d$t10,RASTER_COINCIDENCIA=d$res$ruta_cc,
    EXCEL_ESPECIE=d$res$xlsx,stringsAsFactors=FALSE)))
  archivo <- file.path(salida,"COINCIDENCIA_NACIONAL_DEPARTAMENTOS.xlsx")
  openxlsx::write.xlsx(list(NACIONAL=nac,DEPARTAMENTOS=dep,CONTROL_BALANCE=control,
    CONTROL_HISTORICO=hist,MODELOS=meta,METODO=metodo),archivo,overwrite=TRUE)
  utils::write.csv(dep,file.path(salida,"COINCIDENCIA_DEPARTAMENTOS.csv"),
                   row.names=FALSE,fileEncoding="UTF-8")
  utils::write.csv(nac,file.path(salida,"COINCIDENCIA_NACIONAL.csv"),
                   row.names=FALSE,fileEncoding="UTF-8")
  check(file.exists(archivo) && file.info(archivo)$size>0,"Falta consolidado final")
  figura <- generar_macro_verde(datos[ESPECIES_MACRO],salida)
  estado <- if (all(hist$COINCIDE_001_KM2)) "MACRO_R3_Y_TABLAS_GENERADOS" else "MACRO_R3_GENERADO_REVISAR_SUPERFICIES"
  message("LISTO: ",figura,".{png,pdf}")
  writeLines(c(estado,paste("Fecha:",Sys.time()),paste("Especies:",paste(ids,collapse=", ")),
    paste("Excel:",archivo)),file.path(salida,"ESTADO_FIGURA_COINCIDENCIA.txt"))
  invisible(estado)
}

# Verificación previa sin generar los productos de la investigación.
prevuelo <- function() {
  probar_zonal_coincidencia()
  geo <- geografia_coincidencia()
  validar_shp(UPRA_SHP)
  u <- terra::vect(UPRA_SHP)
  check(nzchar(terra::crs(u)) && sum(tolower(names(u))=="aptitud")==1L,
    "UPRA sin CRS o atributo aptitud")
  rm(u)
  if (SOLO_MACRO_FINAL) {
    for (id in ESPECIES_MACRO) {
      x <- leer_modelo_final(id)
      message(id," | modelo histórico, métricas y T10 OK")
      rm(x)
    }
  } else {
    for (id in ESPECIES_MACRO) {
      out <- file.path(DIR_MOD,id)
      validar_salida(out)
    }
    for (i in seq_len(nrow(CONTRATO$m))) {
      m <- CONTRATO$m[i,,drop=FALSE]
      b <- terra::rast(unname(as.character(m[1,paste0("RUTA_BIO",1:19)])))
      g <- sf::st_read(m$GPKG_CN10_TERRESTRE,quiet=TRUE)
      check(terra::nlyr(b)==19L && terra::is.lonlat(b) &&
        all(abs(terra::res(b)-1/120)<1e-6) && nrow(g)==1L &&
        all(sf::st_is_valid(g)) && !any(sf::st_is_empty(g)),
        paste(m$ID_ESPECIE,"BIO o M terrestre inválidos"))
      message(m$ID_ESPECIE," | 19 BIO y M terrestre OK")
    }
  }
  message("PREVUELO MOD CORRECTO | contrato M, cartografía, UPRA y suma zonal")
}
CONTRATO <- validar_m()
prevuelo()
if (!PREVUELO) {
  dir.create(DIR_MOD,recursive=TRUE,showWarnings=FALSE)
  if (SOLO_MACRO_FINAL) dir.create(DIR_FINAL,recursive=TRUE,showWarnings=FALSE)
  estado_global <- file.path(if (SOLO_MACRO_FINAL) DIR_FINAL else DIR_MOD,"ESTADO_MULTIESPECIE.txt")
  writeLines(c("MOD_EN_PROCESO",paste("Fecha:",Sys.time())),estado_global)
  tryCatch({
    if (!SOLO_MACRO_FINAL) for (id in ESPECIES_MACRO) {
      ejecutar_especie(id)
      invisible(gc(verbose=FALSE))
    }
    estado_macro <- consolidar_productos_finales(ESPECIES_MACRO)
    estado_general <- if (estado_macro=="MACRO_R3_GENERADO_REVISAR_SUPERFICIES") "REVISAR_SUPERFICIES" else
      if (SOLO_MACRO_FINAL) "POSPROCESAMIENTO_TERMINADO" else "MOD_CORRIDA_COMPLETA"
    writeLines(c(estado_general,
      estado_macro,paste("MD5 LIMPIO:",CONTRATO$h),paste("Fecha:",Sys.time())),estado_global)
    message("MOD COMPLETO | ",estado_macro)
  },error=function(e) {
    writeLines(c("MOD_INCOMPLETO",conditionMessage(e)),estado_global)
    stop(conditionMessage(e),call.=FALSE)
  })
}
