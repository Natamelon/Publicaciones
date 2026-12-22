# GBIF | A1 — Ocurrencias y depuración
# Revisión editorial: 2026-12-21. Tres especies; salidas necesarias.

# Dependencias ----
options(repos=c(CRAN="https://cloud.r-project.org"),timeout=900)
paquetes <- c("rgbif","readxl","openxlsx","sf","CoordinateCleaner",
              "countrycode","dplyr","jsonlite","rnaturalearth","rnaturalearthdata","zip","digest")
faltan <- paquetes[!vapply(paquetes,requireNamespace,logical(1),quietly=TRUE)]
if(length(faltan)) stop("Instala las dependencias faltantes en una sesión separada: ",
 paste(faltan,collapse=", "),". Ejemplo: install.packages(c(",
 paste(shQuote(faltan),collapse=", "),"))")
for(p in paquetes) suppressPackageStartupMessages(library(p,character.only=TRUE))

# Configuración ----
DIR <- file.path(path.expand(Sys.getenv("A1_RAIZ", unset="~/Documents/Autónomo/A1")), "GBIF")
XLSX <- file.path(DIR,"GBIF.xlsx")
ORIG <- file.path(DIR,"01_ORIGINALES")
CART <- file.path(DIR,"02_CARTOGRAFIA_WGSRPD")
SAL <- file.path(DIR,"03_AUDITORIA")
DIR_LIMPIO <- file.path(DIR,"04_LIMPIO")
for(p in c(DIR,ORIG,CART,SAL,DIR_LIMPIO)) {
 dir.create(p,recursive=TRUE,showWarnings=FALSE)
 if(!dir.exists(p) || file.access(p,2L)!=0L) stop("Carpeta no escribible: ",p)
}
# Insumo: libro histórico GBIF.xlsx o ESPECIES.xlsx; no sobrescribir antes de validar.
INSUMO <- if(file.exists(XLSX)) XLSX else file.path(DIR,"ESPECIES.xlsx")
if(!file.exists(INSUMO)) stop("Falta GBIF.xlsx o ESPECIES.xlsx en ",DIR)
CC_TESTS <- c("capitals","centroids","institutions","gbif","countries",
              "seas","zeros","equal","outliers")
CC_ABBR <- c(capitals=".cap",centroids=".cen",institutions=".inst",
             gbif=".gbf",countries=".con",seas=".sea",zeros=".zer",
             equal=".equ",outliers=".otl")
CC_OBJ <- paste0("CC_",c("capitals","centroids","institutions","gbif","countries","MAR_10M"))
CC_NA <- c("CC_capitals","CC_centroids","CC_gbif","CC_countries","CC_equal","CC_institutions","CC_outliers")
REG_OK <- c("COINCIDENCIA_EXACTA","ALIAS_CODIGO_OFICIAL")
RAD_CAP <- 10000; RAD_CEN <- 1000; RAD_INST <- 100
CHECKLIST <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c" # GBIF Backbone
VERSION <- "GBIF-A1-2026-12-21-R5" # Revisión del proceso original de 2026-10-25
# Filtro geográfico: solo Native to (WGSRPD nivel 3); sin filtro continental.
# Recalcular filtros; reutilizar ZIP solo con procedencia y MD5 válidos.

# Utilidades ----
normal <- function(x) {
 x <- as.character(x); x[is.na(x)] <- ""
 x <- iconv(x,to="ASCII//TRANSLIT",sub="")
 tolower(trimws(gsub("[[:space:]]+"," ",x)))
}
txt <- function(x) {x<-as.character(x);x[is.na(x)]<-"";trimws(x)}
getcol <- function(d,n) if(n %in% names(d)) txt(d[[n]]) else rep("",nrow(d))
num <- function(x) suppressWarnings(as.numeric(x))
coord_validas <- function(lon,lat)
 is.finite(lon) & is.finite(lat) & abs(lon)<=180 & abs(lat)<=90
puntos <- function(lon,lat,crs)
 sf::st_transform(sf::st_as_sf(data.frame(lon=lon,lat=lat),
                              coords=c("lon","lat"),crs=4326),crs)
fallas <- function(x,cols) Reduce(`|`,lapply(x[cols],function(z) z %in% FALSE))
faltantes <- function(x,cols) Reduce(`|`,lapply(x[cols],is.na))
unidades_native <- function(x) {
 u <- txt(unlist(strsplit(x,",",fixed=TRUE)))
 u[nzchar(u)]
}
writecsv <- function(d,nm) utils::write.csv(d,file.path(SAL,paste0(nm,".csv")),
                                            row.names=FALSE,na="",fileEncoding="UTF-8")
logfile <- file.path(SAL,"BITACORA.txt")
PREVUELO <- Sys.getenv("A1_PREVUELO",unset="0")=="1"
if(!PREVUELO) writeLines(c("EN_PROCESO_NO_VALIDADO",paste("Versión",VERSION),as.character(Sys.time())),
                          file.path(SAL,"ESTADO_GBIF.txt"))
logg <- function(...) cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S")," ",... ,"\n",
                           file=logfile,append=TRUE,sep="")
if(!file.exists(logfile)) writeLines(character(),logfile)
# Versiones registradas en la ejecución del 14-11-2026; la reproducción final se comprueba por huellas.
VERSIONES_BASE <- c(rgbif="3.9.0",readxl="1.5.0.1",openxlsx="4.2.9",sf="1.1.3",
 CoordinateCleaner="3.0.1",countrycode="1.9.0",dplyr="1.2.1",
 jsonlite="2.0.0",rnaturalearth="1.2.0",rnaturalearthdata="1.0.0",zip="3.0.2")
versiones <- vapply(names(VERSIONES_BASE),function(x) as.character(packageVersion(x)),character(1))
dif <- names(VERSIONES_BASE)[versiones!=VERSIONES_BASE]
if(length(dif)) {
 warning("Versiones distintas de la ejecución histórica: ",paste(dif,collapse=", "),
         ". Se verificará la equivalencia antes de publicar.")
 logg("VERSIONES_DIFERENTES ",paste(dif,versiones[dif],collapse="; "))
}
if(as.character(getRversion())!="4.6.1") logg("R_DISTINTO_HISTORICO ",R.version.string)

# Registrar solo avisos CRS inferido de CC tras validar coordenadas WGS84.
CC_CRS_INFERENCIAS <- 0L
cc_controlado <- function(accion, etiqueta, lon, lat) {
 if (!is.numeric(lon) || !is.numeric(lat) ||
     any(!is.finite(lon)) || any(!is.finite(lat)) ||
     any(abs(lon)>180) || any(abs(lat)>90))
   stop("Coordenadas invalidas antes de CoordinateCleaner: ", etiqueta)
 withCallingHandlers(accion(), warning=function(w) {
   if (grepl("\\[vect\\] guessed crs", conditionMessage(w))) {
     CC_CRS_INFERENCIAS <<- CC_CRS_INFERENCIAS+1L
     logg("CRS_INTERNO_COORDINATECLEANER ",etiqueta,
          " | entrada WGS84 EPSG:4326 validada | ", conditionMessage(w))
     invokeRestart("muffleWarning")
   }
 })
}

# Especies del artículo ----
sh <- openxlsx::getSheetNames(INSUMO)
if(!"ESPECIES" %in% sh) stop("El insumo requiere hoja ESPECIES")
e <- readxl::read_excel(INSUMO,sheet="ESPECIES",col_types="text")
if(ncol(e)<2L) stop("ESPECIES requiere A=especie, B=Native to")
OBJETIVO <- c(SP001="Cariniana pyriformis", SP002="Swietenia macrophylla",
              SP003="Cedrela odorata")
# Descargas de la bitácora del 14-11-2026 y huellas de los ZIP suministrados.
REF <- data.frame(ID_ESPECIE=names(OBJETIVO),
 TAXON_KEY=c(3083028L,3190484L,3190511L),
 DOWNLOAD_KEY=c("0007440-261110092616502","0007444-261110092616502","0007446-261110092616502"),
 ZIP_MD5=c("850acf4e23c1b520f82cb76055000bc5","bda690eee0c092a1b64e3ead8f7ffb7d","42725e2621c6c3afdfb9a70452d73c62"),
 CRUDO=c(536L,5760L,20783L),ACEPTADAS=c(425L,3328L,14122L),
 ID_MD5=c("99a5ca4667454d5f98c3b8f5c35559ba","d9615da334a2380cef061137e2320a91","b2d3ab2de97083f714179c69474defc8"),
 COORD_MD5=c("89d55277a9f290f185d7bf12212e447c","9d0ef1bea03046995ca180ad0d5f8c16","b7bf57512f1651f7dbf223758c1b1171"))
huella <- function(x) {
 f <- tempfile(); on.exit(unlink(f))
 writeBin(charToRaw(paste0(paste(sort(x,method="radix"),collapse="\n"),"\n")),f)
 unname(tools::md5sum(f))
}
huella_coord <- function(d) {
 lon <- ifelse(d$LONGITUD==0,0,d$LONGITUD); lat <- ifelse(d$LATITUD==0,0,d$LATITUD)
 huella(paste(d$gbifID,formatC(lon,format="f",digits=10,decimal.mark="."),
                     formatC(lat,format="f",digits=10,decimal.mark="."),sep="\t"))
}
ix <- match(normal(unname(OBJETIVO)),normal(e[[1]]))
if(anyNA(ix) || any(vapply(OBJETIVO,function(sp)
 sum(normal(e[[1]])==normal(sp))!=1L,logical(1))))
 stop("ESPECIES debe contener exactamente una fila por especie del artículo")
e_art <- e[ix,1:2,drop=FALSE]
e_art[[1]] <- unname(OBJETIVO)
especies <- data.frame(ESPECIE=unname(OBJETIVO),NATIVE_TO=txt(e_art[[2]]),
                       ID_ESPECIE=names(OBJETIVO))
if(any(!nzchar(especies$NATIVE_TO))) stop("Falta Native to para una especie del artículo")
logg("Especies A1: ",paste(names(OBJETIVO),OBJETIVO,collapse="; "))

# Prueba de coordenadas (0,0).
es_00 <- function(lon,lat) is.finite(lon)&is.finite(lat)&lon==0&lat==0
stopifnot(es_00(0,0), !es_00(-54,0), !es_00(0,5), !es_00(NA_real_,0))

# Regiones WGSRPD ----
fgeo <- file.path(CART,"level3.geojson")
WGS_SHA <- "c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840"
sha <- function(f) digest::digest(file=f,algo="sha256")
if(!file.exists(fgeo)) {
 ftmp <- tempfile(fileext=".geojson")
 utils::download.file("https://raw.githubusercontent.com/tdwg/wgsrpd/master/geojson/level3.geojson",
                     ftmp,mode="wb",quiet=FALSE)
 if(!identical(sha(ftmp),WGS_SHA)) {
  unlink(ftmp); stop("WGSRPD en línea difiere de la fuente histórica. Aporta level3.geojson original en ",CART)
 }
 if(!file.copy(ftmp,fgeo)) stop("No se pudo guardar WGSRPD")
 unlink(ftmp)
}
if(!identical(sha(fgeo),WGS_SHA))
 stop("level3.geojson no coincide con la huella histórica de BITACORA.txt; conservar la fuente original")
wgs <- sf::st_read(fgeo,quiet=TRUE)
if(!all(c("LEVEL3_NAM","LEVEL3_COD") %in% names(wgs)))
 stop("WGSRPD inesperada: faltan LEVEL3_NAM / LEVEL3_COD; no aproximar regiones")
# No asignar un CRS desconocido.
if(is.na(sf::st_crs(wgs))) stop("WGSRPD sin CRS declarado; no se infiere.")
# La extensión mundial puede cruzar el antimeridiano; validar latitudes.
bb_wgs <- sf::st_bbox(wgs)
logg("WGSRPD fuente SHA256: ",sha(fgeo))
logg("WGSRPD CRS origen: ",sf::st_crs(wgs)$input,
     " | bbox: ",paste(round(as.numeric(bb_wgs),6),collapse=", "))
if(any(!is.finite(as.numeric(bb_wgs))))
 stop("WGSRPD tiene extension no finita; revisar fuente cartografica.")
if(identical(sf::st_crs(wgs)$IsGeographic, TRUE) &&
   (bb_wgs["ymin"] < -90.001 || bb_wgs["ymax"] > 90.001)) {
 stop("WGSRPD contiene latitudes imposibles; revisar CRS o cartografia.")
}
wgs <- sf::st_transform(wgs,4326)
if(is.na(sf::st_crs(wgs)) || sf::st_crs(wgs)$epsg != 4326L)
 stop("WGSRPD no pudo transformarse a EPSG:4326")
WGS_CRS_OPERATIVO <- 6933L
reparar_wgs_proyectado <- function(capa, crs_objetivo, etiqueta) {
  z <- tryCatch(sf::st_transform(capa, crs_objetivo),
     error=function(e) stop("Proyeccion WGSRPD ",etiqueta,": ",conditionMessage(e)))
  val <- suppressWarnings(sf::st_is_valid(z, NA_on_exception=TRUE))
  mal <- which(is.na(val) | !val | sf::st_is_empty(z))
  if(length(mal)) {
    logg("WGSRPD ", etiqueta, " requiere reparar ",length(mal)," poligonos")
    # Reparación individual; registrar geometrías irreparables.
    for(j in mal) {
      nuevo <- tryCatch(sf::st_make_valid(sf::st_geometry(z)[j]),
                        error=function(e) NULL)
      if(!is.null(nuevo) && length(nuevo)==1L && !sf::st_is_empty(nuevo))
        sf::st_geometry(z)[j] <- nuevo
    }
  }
  val2 <- suppressWarnings(sf::st_is_valid(z,NA_on_exception=TRUE))
  correcto <- !is.na(val2) & val2 & !sf::st_is_empty(z)
  # No perder ninguna región nativa requerida.
  cod_req <- CODIGOS_NATIVOS
  irreparables <- which(!correcto)
  if(any(as.character(z$LEVEL3_COD[irreparables]) %in% cod_req))
    stop("Una region Native to sigue invalida: ",
         paste(as.character(z$LEVEL3_COD[irreparables]),collapse=", "))
  if(length(irreparables)) {
    writecsv(data.frame(CODIGO=z$LEVEL3_COD[irreparables],
       NOMBRE=z$LEVEL3_NAM[irreparables],
       ESTADO="NO_VERIFICABLE_GEOMETRIA"),
       paste0("WGSRPD_IRREPARABLES_",etiqueta))
    logg("WGSRPD ",etiqueta,": otras regiones no verificables=",length(irreparables))
  }
  z <- z[correcto,,drop=FALSE]
  if(is.na(sf::st_crs(z)) || sf::st_crs(z)$epsg != as.integer(crs_objetivo))
    stop("CRS invalido WGSRPD ",etiqueta)
  if(!all(cod_req %in% z$LEVEL3_COD))
    stop("No permanecen todas las unidades Native to tras reparacion")
  z
}
# Prueba de transformación de puntos al CRS operativo.
p_prueba <- puntos(c(-75,-65),c(5,10),WGS_CRS_OPERATIVO)
if (any(!is.finite(sf::st_coordinates(p_prueba))) ||
    sf::st_crs(p_prueba)$epsg != WGS_CRS_OPERATIVO)
 stop("Prueba inicial de CRS operativo fallida")
logg("CRS puntos GBIF EPSG:4326 -> operativo EPSG:",WGS_CRS_OPERATIVO,
     "; WGSRPD EPSG:4326 -> operativo EPSG:",WGS_CRS_OPERATIVO)

wgs$NORM <- normal(wgs$LEVEL3_NAM)
registros_native <- sort(unique(unidades_native(especies$NATIVE_TO)))
regiones <- data.frame(POWO=registros_native,WGSRPD_NOMBRE="",WGSRPD_CODIGO="",
                      ESTADO="SIN_CORRESPONDENCIA",FUENTE="",stringsAsFactors=FALSE)
# Alias verificados por código WGSRPD oficial.
ALIAS_TDWG <- data.frame(
 POWO=c("Panamá","Suriname","Leeward Is.","Cayman Is","Windward Is"),
 CODIGO=c("PAN","SUR","LEE","CAY","WIN"),
 FUENTE=c("TDWG WGSRPD nivel 3; Panama=PAN (tilde en entrada)",
          "TDWG WGSRPD nivel 3; Suriname=SUR",
          "TDWG WGSRPD nivel 3; Leeward Islands=LEE",
          "TDWG WGSRPD nivel 3; Cayman Islands=CAY",
          "TDWG WGSRPD nivel 3; Windward Islands=WIN"),
 stringsAsFactors=FALSE)
for(j in seq_len(nrow(regiones))) {
 ix <- which(wgs$NORM==normal(regiones$POWO[j]))
 estado <- "COINCIDENCIA_EXACTA"; fuente <- "TDWG/WGSRPD level3.geojson"
 if(length(ix)!=1L) {
   k <- which(normal(ALIAS_TDWG$POWO)==normal(regiones$POWO[j]))
   if(length(k)!=1L) next
   ix <- which(wgs$LEVEL3_COD==ALIAS_TDWG$CODIGO[k])
   estado <- if(length(ix)==1L) "ALIAS_CODIGO_OFICIAL" else "POLIGONO_OFICIAL_NO_DISPONIBLE"
   fuente <- ALIAS_TDWG$FUENTE[k]
 }
 regiones$ESTADO[j] <- estado
 regiones$FUENTE[j] <- fuente
 if(length(ix)==1L) {
   regiones$WGSRPD_NOMBRE[j] <- wgs$LEVEL3_NAM[ix]
   regiones$WGSRPD_CODIGO[j] <- wgs$LEVEL3_COD[ix]
 }
}
# Detener si no se resuelven todas las regiones nativas.
if(any(!regiones$ESTADO %in% REG_OK)) {
  writecsv(regiones,"PREVUELO_REGIONES_POWO")
  stop("PREVUELO: denominaciones Native to sin correspondencia oficial; revisar 03_AUDITORIA/PREVUELO_REGIONES_POWO.csv")
}

# Proyectar y reparar las regiones.
CODIGOS_NATIVOS <- unique(as.character(regiones$WGSRPD_CODIGO))
CODIGOS_NATIVOS <- CODIGOS_NATIVOS[nzchar(CODIGOS_NATIVOS)]
if(!length(CODIGOS_NATIVOS)) stop("Sin unidades Native to para verificar")
wgs_m <- reparar_wgs_proyectado(wgs,WGS_CRS_OPERATIVO,"OPERATIVO_6933")
logg("WGSRPD nivel 3: regiones Native to verificadas=",length(CODIGOS_NATIVOS),
     "; regiones cartograficas operativas=",nrow(wgs_m))

# Importación de ZIP históricos ----
importar_zip <- function(zip) {
 entradas <- utils::unzip(zip,list=TRUE)$Name
 tabla <- entradas[grepl("\\.csv$",entradas,ignore.case=TRUE)]
 if(length(tabla)!=1L) stop("ZIP histórico sin una única tabla CSV: ",zip)
 dest <- tempfile("GBIF_import_"); dir.create(dest)
 on.exit(unlink(dest,recursive=TRUE))
 ruta <- utils::unzip(zip,files=tabla,exdir=dest)
 if(length(ruta)!=1L || !file.exists(ruta)) stop("No se pudo extraer ",tabla)
 # SIMPLE_CSV de GBIF es TSV; conservar #, identificadores y campos completos.
 d <- utils::read.table(ruta,header=TRUE,sep="\t",quote="",comment.char="",
            colClasses="character",check.names=FALSE,fill=FALSE,
            row.names=NULL,fileEncoding="UTF-8",na.strings="")
 oblig <- c("gbifID","taxonKey","speciesKey","scientificName","taxonRank",
            "decimalLongitude","decimalLatitude","countryCode","establishmentMeans","locality")
 if(!all(oblig %in% names(d)) || ncol(d)!=50L || !nrow(d) ||
    anyNA(d$gbifID) || any(!nzchar(d$gbifID)) || anyDuplicated(d$gbifID))
  stop("Esquema o identificadores incompatibles con ZIP histórico: ",tabla)
 d
}
# Reintentos ante fallos de GBIF.
reintentar_gbif <- function(accion, etiqueta, n=4L) {
 ultimo <- NULL
 for (i in seq_len(n)) {
  res <- tryCatch(accion(),error=function(e) { ultimo <<- conditionMessage(e); NULL })
  if (!is.null(res)) return(res)
  logg("ERROR_GBIF ",etiqueta," intento=",i,"/",n," : ",ultimo)
  if(i<n) Sys.sleep(c(8,25,60)[min(i,3L)])
 }
 stop("GBIF no disponible tras ",n," intentos en ",etiqueta,
      ": ",ultimo,". Los datos anteriores permanecen intactos.")
}
# Recuperar exclusivamente las descargas empleadas en A1; no generar solicitudes nuevas.
descarga <- function(r) {
 sp <- OBJETIVO[[r$ID_ESPECIE]]; k <- r$DOWNLOAD_KEY
 archivos <- list.files(ORIG,pattern="\\.zip$",full.names=TRUE,ignore.case=TRUE)
 md5 <- if(length(archivos)) unname(tools::md5sum(archivos)) else character()
 zip <- archivos[!is.na(md5) & md5==r$ZIP_MD5]
 if(!length(zip)) {
  destino <- file.path(ORIG,paste0(k,".zip"))
  if(file.exists(destino))
   stop("ZIP existente con huella distinta: ",destino,". Conserva el original suministrado.")
  tmp <- tempfile("GBIF_descarga_");dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  reintentar_gbif(function() rgbif::occ_download_get(k,path=tmp,overwrite=TRUE),paste0(sp," ZIP histórico"))
  f <- list.files(tmp,pattern="\\.zip$",full.names=TRUE)
  if(length(f)!=1L || !identical(unname(tools::md5sum(f)),r$ZIP_MD5))
   stop("ZIP recuperado no coincide con el archivo histórico de ",sp)
  if(!file.copy(f,destino)) stop("No se pudo guardar ZIP histórico: ",destino)
  zip <- destino
 }
 zip <- zip[1]
 d <- importar_zip(zip)
 sk <- num(d$speciesKey)
 if(nrow(d)!=r$CRUDO || !identical(huella(d$gbifID),r$ID_MD5) ||
    anyNA(sk) || any(sk!=r$TAXON_KEY) || anyNA(num(d$taxonKey)))
  stop("Registros, identificadores o claves incompatibles con la descarga de ",sp)
 # Metadata existente de GBIF; si falta, intentar recuperarla sin pedir credenciales ni crear una descarga.
 fm <- file.path(ORIG,paste0(r$ID_ESPECIE,"_METADATA.rds"))
 meta <- if(file.exists(fm)) tryCatch(readRDS(fm),error=function(e) NULL) else NULL
 meta_ok <- function(m) is.list(m) && identical(as.character(m$key),k) &&
                        isTRUE(num(m$totalRecords)==r$CRUDO)
 if(!meta_ok(meta)) {
  if(file.exists(fm)) logg("METADATA_EXISTENTE_NO_COINCIDE ",sp,"; se conserva sin sobrescribir")
  meta <- tryCatch(rgbif::occ_download_meta(k,curlopts=list(timeout=20,connecttimeout=10)),
                   error=function(e) NULL)
  if(!meta_ok(meta)) meta <- NULL
  if(!is.null(meta) && !file.exists(fm)) saveRDS(meta,fm)
 }
 if(is.null(meta)) logg("METADATA_NO_DISPONIBLE ",sp,"; ZIP e ID verificados con la referencia histórica")
 saveRDS(list(species=sp,taxonKey=r$TAXON_KEY,checklist=CHECKLIST,n=nrow(d),
              zip=normalizePath(zip),md5=r$ZIP_MD5,download_key=k,
              id_md5=r$ID_MD5,doi=if(is.null(meta)) NULL else meta$doi,
              verified_at=as.character(Sys.time())),
         file.path(ORIG,paste0(r$ID_ESPECIE,"_CACHE_PROCEDENCIA.rds")))
 logg("ZIP_HISTORICO_VERIFICADO ",sp," registros=",nrow(d)," key=",k)
 d
}

# Natural Earth ----
paises_geo <- rnaturalearth::ne_countries(scale="medium",returnclass="sf")
if(is.na(sf::st_crs(paises_geo))) stop("Natural Earth sin CRS; no se infiere")
paises_geo <- sf::st_transform(paises_geo,WGS_CRS_OPERATIVO)
paises_geo <- sf::st_make_valid(paises_geo)
# Mapa base y diagnóstico de fronteras; no decide Native to.
paises_mapa_4326 <- sf::st_transform(paises_geo,4326)
stopifnot(sf::st_crs(paises_mapa_4326)$epsg==4326L,
          sf::st_crs(paises_geo)$epsg==WGS_CRS_OPERATIVO)

# Prevuelo: verificar archivos, claves, huellas, cartografía y API antes de depurar.
datos_zip <- setNames(lapply(seq_len(nrow(REF)),function(i) descarga(REF[i,,drop=FALSE])),REF$ID_ESPECIE)
args_cc <- names(formals(CoordinateCleaner::clean_coordinates))
if(!all(c("lon","lat","countries","species","tests","capitals_rad","centroids_rad","inst_rad","value") %in% args_cc))
 stop("Versión de CoordinateCleaner incompatible; usar la registrada en EJECUCION.txt")
zipcmd <- Sys.getenv("R_ZIPCMD",unset="zip")
if(!nzchar(Sys.which(zipcmd)) && !file.exists(zipcmd))
 stop("No está disponible el comando zip requerido por la validación XLSX: ",zipcmd)
aplicar_cc <- function(entrada,sp) {
 z <- cc_controlado(function() CoordinateCleaner::clean_coordinates(
   entrada,lon="lon",lat="lat",countries="iso3",species="species",
   tests=CC_TESTS,capitals_rad=RAD_CAP,centroids_rad=RAD_CEN,
   inst_rad=RAD_INST,value="spatialvalid",verbose=FALSE),
   paste0(sp," clean_coordinates"),entrada$lon,entrada$lat)
 if(!is.data.frame(z) || nrow(z)!=nrow(entrada) ||
    !isTRUE(all.equal(as.numeric(z$lon),entrada$lon)) ||
    !isTRUE(all.equal(as.numeric(z$lat),entrada$lat)) ||
    !all(unname(CC_ABBR) %in% names(z)))
  stop("CoordinateCleaner no preservó las filas o banderas esperadas: ",sp)
 z
}
cc_mar10 <- function(ec,sp) {
 r <- reintentar_gbif(function() cc_controlado(
       function() CoordinateCleaner::cc_sea(ec,lon="lon",lat="lat",
         scale=10,value="flagged",verbose=FALSE),
       paste0(sp," cc_sea_10m"),ec$lon,ec$lat),paste0(sp," validacion_mar_10m"),n=2L)
 if(length(r)!=nrow(ec)) stop("CC.mar 10m longitud de salida incorrecta")
 as.logical(r)
}
if(PREVUELO) {
 # Prueba real pequeña de dependencias espaciales y dispositivos gráficos.
 d0 <- datos_zip[["SP001"]]
 x0 <- num(d0$decimalLongitude); y0 <- num(d0$decimalLatitude)
 sel <- which(coord_validas(x0,y0) & !es_00(x0,y0) & num(d0$taxonKey)==REF$TAXON_KEY[1] &
               nzchar(txt(d0$countryCode)))
 muestra <- data.frame(lon=x0[sel],lat=y0[sel],species=unname(OBJETIVO[1]),
   iso3=suppressWarnings(countrycode::countrycode(txt(d0$countryCode[sel]),"iso2c","iso3c",warn=FALSE)))
 muestra <- head(muestra[!duplicated(muestra[c("lon","lat")]) & !is.na(muestra$iso3),],30)
 if(nrow(muestra)<7L) stop("No hay suficientes coordenadas para la prueba previa de CC")
 invisible(aplicar_cc(muestra,"PREVUELO"))
 invisible(cc_mar10(muestra[1:2,c("lon","lat")],"PREVUELO"))
 for(tipo in c("png","pdf")) {
  f <- tempfile(fileext=paste0(".",tipo))
  if(tipo=="png") grDevices::png(f,width=400,height=300) else grDevices::pdf(f,width=4,height=3)
  tryCatch({graphics::plot.new();graphics::title(main="Prueba GBIF A1")},
           finally=grDevices::dev.off())
  if(!file.exists(f) || file.info(f)$size<=0) stop("Dispositivo gráfico no disponible: ",tipo)
  unlink(f)
 }
 message("PREVUELO CORRECTO: ZIP, cartografía, paquetes, prueba CC y dispositivos PNG/PDF.")
 message("Para ejecutar todos los filtros y salidas: Sys.unsetenv('A1_PREVUELO'); source('GBIF.R')")
} else {
# Depuración ----
all_crudo<-list(); all_filtros<-list(); all_res<-list()
for(i in seq_len(nrow(especies))) {
 sp<-especies$ESPECIE[i];id<-especies$ID_ESPECIE[i]
 message("GBIF ",id," / ",sp)
 objetivo<-REF$TAXON_KEY[match(id,REF$ID_ESPECIE)]
 d<-datos_zip[[id]]
 if(!"gbifID" %in% names(d)) stop("Sin gbifID: ",sp)
 d$ID_ESPECIE<-id; d$ESPECIE_OBJETIVO<-sp
 d$ID_REGISTRO<-paste(id,getcol(d,"gbifID"),sep=":")
 if(anyDuplicated(d$ID_REGISTRO)) stop("gbifID duplicado: ",sp)
 all_crudo[[i]]<-d
 # Claves del Backbone documentadas en 2026; los ZIP históricos no tienen claves taxonómicas ausentes.
 ak <- num(getcol(d,"acceptedTaxonKey")); tk <- num(getcol(d,"taxonKey"))
 tax_ok <- (!is.na(ak) & ak==objetivo) | (is.na(ak) & !is.na(tk) & tk==objetivo)
 # No aceptar identificaciones supraespecíficas.
 rank_gbif <- toupper(getcol(d,"taxonRank"))
 tax_ok[rank_gbif %in% c("GENUS","FAMILY","ORDER","CLASS","PHYLUM","KINGDOM")] <- FALSE
 tax_ok[is.na(tax_ok)]<-FALSE
 lon<-num(getcol(d,"decimalLongitude"));lat<-num(getcol(d,"decimalLatitude"))
 valid<-coord_validas(lon,lat)
 coord_ausente <- !is.finite(lon) | !is.finite(lat)
 coord_fuera_rango <- is.finite(lon)&is.finite(lat)&
                      (abs(lon)>180 | abs(lat)>90)
 # 1. Coordenadas y taxonomía
 coord_elegible <- valid & !es_00(lon,lat)
 etapa_coord <- ifelse(coord_ausente,"EXCLUIR_COORDENADAS_AUSENTES",
                 ifelse(coord_fuera_rango,"EXCLUIR_COORDENADAS_INVALIDAS",
                 ifelse(!coord_elegible,"EXCLUIR_COORD_0_0","PASA")))
 cc<-data.frame(matrix(NA,nrow(d),length(CC_TESTS)))
 names(cc)<-paste0("CC_",CC_TESTS)
 iso2<-toupper(getcol(d,"countryCode"))
 iso3<-suppressWarnings(countrycode::countrycode(iso2,"iso2c","iso3c",warn=FALSE))
 iso3[!nzchar(iso2)]<-NA_character_
 # 2. CoordinateCleaner (FALSE = prueba fallida).
 elegibles_cc <- coord_elegible & tax_ok
 if(any(elegibles_cc)) {
  entrada<-data.frame(lon=lon[elegibles_cc],lat=lat[elegibles_cc],species=sp,
                      iso3=iso3[elegibles_cc])
  z <- aplicar_cc(entrada,sp)
  for(nm in CC_TESTS)
    cc[[paste0("CC_",nm)]][elegibles_cc] <- as.logical(z[[CC_ABBR[[nm]]]])
 }
 # Regla (0,0) independiente de CC.zeros; ceros aislados no excluyen.
 es_cero <- valid & es_00(lon,lat)
 conflicto <- es_cero & !is.na(cc$CC_zeros) & !(cc$CC_zeros %in% FALSE)
 if(any(conflicto)) logg(id," ALERTA CC.zeros: ",sum(conflicto)," conflictos con (0,0)")
 cc$CC_zeros[es_cero] <- FALSE
 cc$CC_ZER_CONFLICTO <- conflicto
 cc$CC_ZER_NUMERICO <- es_cero
 # CC.sea: contrastar fallos o NA con Natural Earth 1:10m; solo FALSE excluye.
 cc$CC_MAR_10M <- rep(NA,nrow(d))
 fmar <- which(elegibles_cc & (cc$CC_seas %in% FALSE | is.na(cc$CC_seas)))
 if(length(fmar)) {
  ec <- data.frame(lon=lon[fmar],lat=lat[fmar])
  cc$CC_MAR_10M[fmar] <- cc_mar10(ec,sp)
 }
 mar_sin_resolver <- elegibles_cc &
     (cc$CC_seas %in% FALSE | is.na(cc$CC_seas)) &
     is.na(cc$CC_MAR_10M)
 # Distancia al borde del país declarado (AEQD local); solo diagnóstico.
 cc$FRONTERA_DIST_M <- rep(NA_real_,nrow(d))
 cc$FRONTERA_1000M <- rep(NA,nrow(d))
 cc$FRONTERA_5000M <- rep(NA,nrow(d))
 if(any(valid & !is.na(iso3))) {
   cod_geo <- if("iso_a3_eh" %in% names(paises_geo)) "iso_a3_eh" else "iso_a3"
   for(cod in unique(iso3[valid & !is.na(iso3)])) {
     ii <- which(valid & iso3==cod)
     pp <- paises_geo[which(as.character(paises_geo[[cod_geo]])==cod),,drop=FALSE]
     if(!nrow(pp)) next
     tryCatch({
       lon0 <- stats::median(lon[ii],na.rm=TRUE)
       lat0 <- stats::median(lat[ii],na.rm=TRUE)
       proy_local <- paste0("+proj=aeqd +lat_0=",format(lat0,scientific=FALSE),
                   " +lon_0=",format(lon0,scientific=FALSE),
                   " +datum=WGS84 +units=m +no_defs +type=crs")
       pts <- puntos(lon[ii],lat[ii],proy_local)
       pp_local <- sf::st_transform(pp,proy_local)
       if(!isTRUE(sf::st_crs(pts)==sf::st_crs(pp_local)))
         stop("CRS diferente entre puntos y fronteras: ",cod)
       borde <- sf::st_boundary(sf::st_union(sf::st_make_valid(pp_local)))
       dst <- as.numeric(sf::st_distance(pts,borde))
       cc$FRONTERA_DIST_M[ii] <- dst
       cc$FRONTERA_1000M[ii] <- dst <= 1000
       cc$FRONTERA_5000M[ii] <- dst <= 5000
     },error=function(err) {
       logg("Diagnostico fronterizo no verificable: ",cod," ",
            conditionMessage(err))
     })
   }
 }
 etapa_tax <- ifelse(etapa_coord!="PASA","NO_APLICA_COORDENADAS",
                     ifelse(tax_ok,"VERIFICADO","EXCLUIR_TAXONOMIA_NO_VERIFICADA"))
 pasa_preliminar <- coord_elegible & tax_ok

 alerta<-function(campo) cc[[campo]] %in% FALSE
 cc_obj_pre <- !valid | es_cero | fallas(cc,CC_OBJ)
 # CC.equal se resuelve tras Native to; CC.outliers excluye por precaución.
 etapa_cc<-ifelse(!pasa_preliminar,"NO_APLICA",
                  ifelse(cc_obj_pre,"EXCLUIR_CC",
                  ifelse(alerta("CC_outliers"),"EXCLUIR_CC_ATIPICO","PASA")))
 pasa_cc<-pasa_preliminar & etapa_cc=="PASA"

 # 3. Establecimiento y otros criterios
 est<-normal(getcol(d,"establishmentMeans"))
 est_no<-est %in% c("managed","introduced","invasive","naturalised",
                    "naturalized","cultivated")
 campo_info<-paste(getcol(d,"locality"),getcol(d,"habitat"),
       getcol(d,"occurrenceRemarks"),getcol(d,"samplingProtocol"))
 indicio_cultivo<-grepl("cultivat|plantation|botanic(al)? garden|nursery|planted|jardin botan|vivero|sembrad",
                        normal(campo_info),perl=TRUE)
 sospecha_cc <- elegibles_cc & (faltantes(cc,CC_NA) |
     (is.na(cc$CC_seas) & is.na(cc$CC_MAR_10M)) | mar_sin_resolver)
 sospecha_otros<-indicio_cultivo | sospecha_cc
 etapa_otros<-ifelse(!pasa_cc,"NO_APLICA",
                  ifelse(est_no,"EXCLUIR_ESTABLECIMIENTO",
                  ifelse(sospecha_otros,"EXCLUIR_NO_VERIFICABLE_OTROS","PASA")))
 pasa_otros<-pasa_cc & etapa_otros=="PASA"

 # 4. Native to (intersección WGSRPD)
 units<-unidades_native(especies$NATIVE_TO[i])
 rs_ok<-regiones[normal(regiones$POWO) %in% normal(units) &
                  regiones$ESTADO %in% REG_OK,,drop=FALSE]
 todas_resueltas<-length(units)>0 &&
   length(unique(normal(rs_ok$POWO)))==length(unique(normal(units)))
 dentro<-rep(NA,nrow(d)); nombre_unidad<-rep("",nrow(d))
 unidad_del_punto<-rep("",nrow(d)); codigo_del_punto<-rep("",nrow(d))
 estado_geometria<-rep("NO_APLICA",nrow(d))
 aa<-which(pasa_otros & valid)
 if(length(aa)) {
  if(!nrow(rs_ok)) {
    estado_geometria[aa]<-"NO_SE_RESOLVIO_NINGUNA_UNIDAD_NATIVA"
  } else {
    pts_m<-puntos(lon[aa],lat[aa],WGS_CRS_OPERATIVO)
    if(!isTRUE(sf::st_crs(pts_m)==sf::st_crs(wgs_m)))
      stop("CRS incompatibles en interseccion Native to para ",sp)
    # Comprobar unidades nativas y no nativas; sin polígono = no verificable.
    hits_all<-sf::st_intersects(pts_m,wgs_m,sparse=TRUE)
    cod_nat<-unique(rs_ok$WGSRPD_CODIGO)
    for(k in seq_along(aa)) {
      hit<-hits_all[[k]]
      if(!length(hit)) {
       estado_geometria[aa[k]]<-"SIN_UNIDAD_WGSRPD_VERIFICABLE"
       next
      }
      nombres<-as.character(wgs_m$LEVEL3_NAM[hit])
      codigos<-as.character(wgs_m$LEVEL3_COD[hit])
      unidad_del_punto[aa[k]]<-paste(unique(nombres),collapse="; ")
      codigo_del_punto[aa[k]]<-paste(unique(codigos),collapse="; ")
      compatibles<-codigos %in% cod_nat
      dentro[aa[k]]<-if(any(compatibles)) TRUE else
         if(todas_resueltas) FALSE else NA
      nombre_unidad[aa[k]]<-if(any(compatibles))
        paste(unique(nombres[compatibles]),collapse="; ") else ""
      estado_geometria[aa[k]]<-if(any(compatibles)) "UNIDAD_NATIVA" else
         if(todas_resueltas) "UNIDAD_NO_NATIVA" else
         "UNIDAD_NO_NATIVA_CON_LISTA_INCOMPLETA"
    }
  }
 }
 etapa_native<-ifelse(!pasa_otros,"NO_APLICA",
     ifelse(is.na(dentro),"NO_VERIFICABLE_WGSRPD",
     ifelse(dentro,"PASA","EXCLUIR_FUERA_NATIVE_TO")))
 logg(id," | Native to regiones resueltas=",nrow(rs_ok)," / ",
  length(unique(normal(units)))," | region nativa=",sum(dentro %in% TRUE),
  " | fuera region=",sum(dentro %in% FALSE),
  " | sin unidad WGSRPD=",sum(estado_geometria=="SIN_UNIDAD_WGSRPD_VERIFICABLE"))

 # CC.equal: excepción si CC.con y Native to son positivos.
 fallo_equal<-alerta("CC_equal") &
                !(dentro %in% TRUE & cc$CC_countries %in% TRUE)

 # Decisión y motivo principal según orden de filtros.
 motivo_principal<-ifelse(etapa_coord!="PASA",
     sub("^EXCLUIR_","",etapa_coord),
   ifelse(!tax_ok,"TAXONOMIA_NO_VERIFICADA",
   ifelse(etapa_cc=="EXCLUIR_CC",
       ifelse(es_cero,"CC_ZER_COORD_0_0","FALLO_CC_OBJETIVO"),
   ifelse(etapa_cc=="EXCLUIR_CC_ATIPICO","CC_OUTLIER_GEOGRAFICO",
   ifelse(etapa_otros=="EXCLUIR_ESTABLECIMIENTO","ESTABLECIMIENTO_NO_SILVESTRE",
   ifelse(etapa_otros=="EXCLUIR_NO_VERIFICABLE_OTROS",
          "OTROS_CRITERIOS_NO_VERIFICABLES",
   ifelse(etapa_native=="EXCLUIR_FUERA_NATIVE_TO","FUERA_NATIVE_TO",
   ifelse(etapa_native!="PASA","NATIVE_TO_NO_VERIFICABLE",
   ifelse(fallo_equal,"CC_EQUAL_NO_RESUELTO","ACEPTAR")))))))))
 error_objetivo <- c("COORDENADAS_AUSENTES","COORDENADAS_INVALIDAS","COORD_0_0",
                     "CC_ZER_COORD_0_0","FALLO_CC_OBJETIVO",
                     "ESTABLECIMIENTO_NO_SILVESTRE","FUERA_NATIVE_TO")
 decision <- ifelse(motivo_principal=="ACEPTAR","ACEPTAR",
              ifelse(motivo_principal %in% error_objetivo,"EXCLUIR_ERROR",
                     "EXCLUIR_NO_VERIFICABLE"))

 # Diagnósticos: CC_TESTS usa FALSE; CC_ZER_* usa TRUE para incidencias.
 causas<-vapply(seq_len(nrow(d)),function(j) {
  v<-character()
  if(!tax_ok[j]) v<-c(v,"TAXONOMIA_NO_VERIFICADA")
  if(etapa_native[j]=="EXCLUIR_FUERA_NATIVE_TO") v<-c(v,"FUERA_NATIVE_TO")
  if(coord_ausente[j]) v<-c(v,"COORDENADAS_AUSENTES")
  if(coord_fuera_rango[j]) v<-c(v,"COORDENADAS_FUERA_RANGO")
  if(isTRUE(es_cero[j])) v<-c(v,"COORD_0_0")
  if(isTRUE(cc$CC_ZER_CONFLICTO[j])) v<-c(v,"ALERTA_CC_ZER_CONFLICTO")
  if(est_no[j]) v<-c(v,"ESTABLECIMIENTO_EXCLUIDO")
  if(indicio_cultivo[j]) v<-c(v,"INDICIO_CULTIVO_NO_CONFIRMADO")
  if(etapa_native[j]=="NO_VERIFICABLE_WGSRPD") v<-c(v,"REGION_TDWG_NO_RESUELTA")
  if(fallo_equal[j]) v<-c(v,"CC_EQUAL_NO_RESUELTO")
  for(nm in paste0("CC_",CC_TESTS)) {
    if(isFALSE(cc[[nm]][j])) {
      if(nm=="CC_zeros" && !isTRUE(es_cero[j])) {
        v<-c(v,"DIAGNOSTICO_CC_ZEROS_COORD_PARCIAL")
      } else {
        v<-c(v,paste0("ALERTA_",nm))
      }
    }
  }
  if(isFALSE(cc$CC_MAR_10M[j])) v<-c(v,"ALERTA_CC_MAR_10M")
  if(!length(v)) "SIN_ALERTAS" else paste(unique(v),collapse=";")
 },character(1))
 pais<-getcol(d,"country");pais[!nzchar(pais)]<-iso2[!nzchar(pais)]
 f<-data.frame(ID_REGISTRO=d$ID_REGISTRO,ID_ESPECIE=id,ESPECIE=sp,
     gbifID=getcol(d,"gbifID"),PAIS_GBIF=pais,COD_PAIS=iso2,
     LONGITUD=lon,LATITUD=lat,CONTINENTE_ESPACIAL=NA_character_,
     PAIS_ESPACIAL=NA_character_,DISCREPANCIA_PAIS_CONTINENTE=FALSE,
     FILTRO_COORDENADAS=etapa_coord,TAXONOMIA=etapa_tax,
     CALIDAD_PREVIA=ifelse(etapa_cc=="EXCLUIR_CC","EXCLUIR_CC_PREVIO",
                          ifelse(pasa_preliminar,"PASA_CC_PREVIO","NO_APLICA")),
     FILTRO_CC=etapa_cc,
     FILTRO_OTROS=etapa_otros,FILTRO_NATIVE_TO=etapa_native,
     UNIDAD_WGSRPD=nombre_unidad,UNIDAD_WGSRPD_PUNTO=unidad_del_punto,
     CODIGO_WGSRPD_PUNTO=codigo_del_punto,ESTADO_GEOMETRIA_WGSRPD=estado_geometria,
     ESTABLECIMIENTO=est,INDICIO_CULTIVO=indicio_cultivo,
     NOTA_CULTIVO=ifelse(indicio_cultivo,
       "INDICIO TEXTUAL: no confirma cultivo; fuera de modelacion por incertidumbre hasta verificacion",
       ""),
     INCERTIDUMBRE_M=num(getcol(d,"coordinateUncertaintyInMeters")),
     cc,MOTIVOS=causas,DECISION_AUTO=decision,
     MOTIVO_PRINCIPAL=motivo_principal,stringsAsFactors=FALSE)

 all_filtros[[i]]<-f
 all_res[[i]]<-data.frame(ID_ESPECIE=id,ESPECIE=sp,CRUDO=nrow(d),
   TAXON_VERIFICADO=sum(tax_ok),
   LLEGAN_NATIVE_TO=sum(pasa_otros),
   FUERA_NATIVE_TO=sum(etapa_native=="EXCLUIR_FUERA_NATIVE_TO"),
   ACEPTAR_AUTO=sum(decision=="ACEPTAR"),REVISAR_AUTO=sum(decision=="REVISAR"),
   EXCLUIR_AUTO=sum(grepl("^EXCLUIR",decision)))
 logg(sp,": original=",nrow(d)," fueraNative=",sum(etapa_native=="EXCLUIR_FUERA_NATIVE_TO"))
}

# Consolidación ----
CRUDO<-dplyr::bind_rows(all_crudo)
FILTROS<-dplyr::bind_rows(all_filtros)
RESUMEN<-dplyr::bind_rows(all_res)
# Verificar exclusiones secuenciales y conteos.
stopifnot(!any(FILTROS$CC_ZER_NUMERICO &
                FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO"),
          !any(FILTROS$CC_ZER_NUMERICO & FILTROS$FILTRO_CC=="PASA"),
          !any(FILTROS$CALIDAD_PREVIA=="EXCLUIR_CC_PREVIO" &
                FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO"),
          !any(FILTROS$FILTRO_OTROS!="PASA" &
                FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO"))
stopifnot(sum(FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO")==sum(RESUMEN$FUERA_NATIVE_TO))

# Cierre ----
FILTROS$DECISION_FINAL <- FILTROS$DECISION_AUTO
FILTROS$TIPO_EXCLUSION <- ifelse(FILTROS$DECISION_FINAL=="EXCLUIR_ERROR",
 "ERROR_O_FILTRO_COMPROBADO",
 ifelse(FILTROS$DECISION_FINAL=="EXCLUIR_NO_VERIFICABLE","SOSPECHA_NO_RESUELTA",""))
# Impedir que instituciones o atípicos entren a LIMPIO.
if(any(FILTROS$DECISION_FINAL=="ACEPTAR" &
       FILTROS$CC_institutions %in% FALSE))
 stop("ERROR AUDITORIA: ocurrencias CC.institutions=FALSE fueron aceptadas")
if(any(FILTROS$DECISION_FINAL=="ACEPTAR" & FILTROS$CC_outliers %in% FALSE))
 stop("ERROR AUDITORIA: ocurrencias CC.outliers=FALSE fueron aceptadas")
FILTROS$DECISION_BINARIA <- ifelse(FILTROS$DECISION_FINAL=="ACEPTAR",
                                  "ACEPTAR","EXCLUIR")
FILTROS$ETAPA_REVISION <- ifelse(FILTROS$DECISION_FINAL=="ACEPTAR",
 "CERRADA_ACEPTADA","CERRADA_EXCLUIDA")
ACEPTADAS<-FILTROS[FILTROS$DECISION_FINAL=="ACEPTAR",]
EXCLUIDAS<-FILTROS[grepl("^EXCLUIR",FILTROS$DECISION_FINAL),]
PENDIENTES<-FILTROS[FILTROS$DECISION_FINAL=="REVISAR",]
stopifnot(nrow(PENDIENTES)==0L,
          nrow(FILTROS)==nrow(ACEPTADAS)+nrow(EXCLUIDAS),
          all(FILTROS$DECISION_BINARIA %in% c("ACEPTAR","EXCLUIR")))
if(nrow(ACEPTADAS)) {
 if(any(!is.finite(ACEPTADAS$LONGITUD)|!is.finite(ACEPTADAS$LATITUD)|
        ACEPTADAS$LONGITUD==0 & ACEPTADAS$LATITUD==0))
  stop("AUDITORIA: aceptadas contienen coordenadas ausentes o (0,0)")
 if(any(ACEPTADAS$FILTRO_COORDENADAS!="PASA"))
  stop("AUDITORIA: aceptadas sin superar coordenadas")
 llave<-paste(ACEPTADAS$ID_ESPECIE,
  format(ACEPTADAS$LONGITUD,digits=16,scientific=FALSE),
  format(ACEPTADAS$LATITUD,digits=16,scientific=FALSE))
 ACEPTADAS$DUP_COORD_EXACTA<-duplicated(llave)
} else ACEPTADAS$DUP_COORD_EXACTA<-logical(0)
PRESENCIAS_UNICAS<-ACEPTADAS[!ACEPTADAS$DUP_COORD_EXACTA,]
conteo <- function(d) vapply(RESUMEN$ID_ESPECIE,function(id) sum(d$ID_ESPECIE==id),integer(1))
RESUMEN$ACEPTADAS <- conteo(ACEPTADAS)
RESUMEN$EXCLUIDAS <- conteo(EXCLUIDAS)
RESUMEN$NO_VERIFICABLES <- conteo(EXCLUIDAS[EXCLUIDAS$DECISION_FINAL=="EXCLUIR_NO_VERIFICABLE",])
RESUMEN$PENDIENTES <- conteo(PENDIENTES)
RESUMEN$UNICA_COORD <- conteo(PRESENCIAS_UNICAS)

# Validar banderas y coordenadas parciales de cero.
stopifnot(!any(!FILTROS$CC_ZER_NUMERICO &
                 grepl("(^|;)ALERTA_CC_ZER_NUMERICO(;|$)", FILTROS$MOTIVOS)),
          !any(!FILTROS$CC_ZER_CONFLICTO &
                 grepl("(^|;)ALERTA_CC_ZER_CONFLICTO(;|$)", FILTROS$MOTIVOS)),
          !any(FILTROS$DECISION_FINAL=="ACEPTAR" &
                 FILTROS$CC_ZER_NUMERICO))
stopifnot(
 isTRUE(any(FILTROS$LONGITUD==-54 & FILTROS$LATITUD==0 &
            !FILTROS$CC_ZER_NUMERICO,na.rm=TRUE) |
        !any(FILTROS$LONGITUD==-54 & FILTROS$LATITUD==0,na.rm=TRUE)))

# Control de calidad ----
qc <- data.frame(ID_REGISTRO=FILTROS$ID_REGISTRO,
  ID_ESPECIE=FILTROS$ID_ESPECIE,
  DECISION_FINAL=FILTROS$DECISION_FINAL,
  MOTIVO_PRINCIPAL=FILTROS$MOTIVO_PRINCIPAL,
  CC=FILTROS$FILTRO_CC,
  OTROS=FILTROS$FILTRO_OTROS,
  NATIVE=FILTROS$FILTRO_NATIVE_TO,
  TAXONOMIA=FILTROS$TAXONOMIA,
  CRS_WGSRPD=sf::st_crs(wgs_m)$input,
  CRS_NATURAL_EARTH=sf::st_crs(paises_geo)$input)
acep_qc <- FILTROS$DECISION_FINAL=="ACEPTAR"
qc$ERROR_SECUENCIA <- acep_qc & (
 FILTROS$TAXONOMIA!="VERIFICADO"|
 FILTROS$FILTRO_CC!="PASA"|
 FILTROS$FILTRO_OTROS!="PASA"|
 FILTROS$FILTRO_NATIVE_TO!="PASA")
qc$ERROR_CERO <- acep_qc & FILTROS$CC_ZER_NUMERICO
qc$ERROR_NATIVE <- FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO" &
 FILTROS$ESTADO_GEOMETRIA_WGSRPD!="UNIDAD_NO_NATIVA"
qc$ERROR_ORDEN <- FILTROS$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO" &
 FILTROS$FILTRO_OTROS!="PASA"
qc$ERROR_COORD <- acep_qc & (FILTROS$FILTRO_COORDENADAS!="PASA" |
 !coord_validas(FILTROS$LONGITUD,FILTROS$LATITUD))
qc$ERROR_CC_FALLO <- acep_qc & fallas(FILTROS,c(CC_OBJ,"CC_outliers"))
qc$ERROR_MAR_ACEPTADA <- acep_qc & FILTROS$CC_MAR_10M %in% FALSE
qc$ERROR_NATIVE_ACEPTADA <- acep_qc &
 FILTROS$ESTADO_GEOMETRIA_WGSRPD!="UNIDAD_NATIVA"
qc$ERROR_CC_MISSING_ACEPTADA <- acep_qc & (faltantes(FILTROS,CC_NA) |
 ((FILTROS$CC_seas %in% FALSE | is.na(FILTROS$CC_seas)) & is.na(FILTROS$CC_MAR_10M)))

# La clase cartográfica se verifica al producir mapas.
qc$ERROR_CLASE <- FALSE
qc$FALLO_CRITICO <- Reduce(`|`,qc[startsWith(names(qc),"ERROR_")])
writecsv(qc,"AUDITORIA_AUTOMATICA_REGISTROS")
if(any(qc$FALLO_CRITICO)) stop("AUDITORIA BLOQUEANTE: ",
 sum(qc$FALLO_CRITICO)," filas. Ver 03_AUDITORIA/AUDITORIA_AUTOMATICA_REGISTROS.csv")

# Resumen de pruebas CC por especie.
AUDITORIA_CC <- dplyr::bind_rows(lapply(split(FILTROS,FILTROS$ID_ESPECIE),function(x)
 data.frame(ID_ESPECIE=x$ID_ESPECIE[1],ESPECIE=x$ESPECIE[1],
 TOTAL=nrow(x),
 COORD_0_0=sum(x$CC_ZER_NUMERICO),
 CC_ZER_FALLAS_DETECCION=sum(x$CC_ZER_CONFLICTO),
 CC_CAP=sum(x$CC_capitals %in% FALSE),
 CC_CEN=sum(x$CC_centroids %in% FALSE),
 CC_GBIF=sum(x$CC_gbif %in% FALSE),
 CC_COUNTRIES=sum(x$CC_countries %in% FALSE),
 CC_SEAS=sum(x$CC_seas %in% FALSE),
 CC_INST_EXCLUYENTE=sum(x$CC_institutions %in% FALSE),
 CC_OUTLIERS_IDENTIFICADOS=sum(x$CC_outliers %in% FALSE),
 CC_OUTLIERS_EXCLUIDOS=sum(x$CC_outliers %in% FALSE & x$DECISION_FINAL!="ACEPTAR"),
 FUERA_NATIVE_SECUENCIAL=sum(x$FILTRO_NATIVE_TO=="EXCLUIR_FUERA_NATIVE_TO"),
 ACEPTADAS=sum(x$DECISION_FINAL=="ACEPTAR"),
 EXCLUIDAS=sum(x$DECISION_FINAL!="ACEPTAR"))))
# Cotejar el conjunto aceptado y sus coordenadas con GBIF.xlsx histórico.
i_ref <- match(AUDITORIA_CC$ID_ESPECIE,REF$ID_ESPECIE)
AUDITORIA_CC$ACEPTADAS_HISTORICAS <- REF$ACEPTADAS[i_ref]
AUDITORIA_CC$MD5_COORD_HISTORICO <- REF$COORD_MD5[i_ref]
AUDITORIA_CC$MD5_COORD_REPRODUCIDO <- vapply(AUDITORIA_CC$ID_ESPECIE,function(id)
 huella_coord(ACEPTADAS[ACEPTADAS$ID_ESPECIE==id,,drop=FALSE]),character(1))
AUDITORIA_CC$COINCIDE_HISTORICO <- with(AUDITORIA_CC,
 ACEPTADAS==ACEPTADAS_HISTORICAS & MD5_COORD_REPRODUCIDO==MD5_COORD_HISTORICO)
writecsv(AUDITORIA_CC,"AUDITORIA_CC")
stopifnot(all(AUDITORIA_CC$TOTAL==AUDITORIA_CC$ACEPTADAS+AUDITORIA_CC$EXCLUIDAS))
if(!all(AUDITORIA_CC$COINCIDE_HISTORICO))
 stop("REPRODUCCIÓN DIFERENTE DEL ARTÍCULO; consultar AUDITORIA_CC.csv. No se publicará LIMPIO.")

writeLines(c(paste("Inferencias internas de CRS en CoordinateCleaner:",
                   CC_CRS_INFERENCIAS),
             "Se registraron solo dentro de CoordinateCleaner despues de",
             "validar longitudes/latitudes WGS84; no se corrigio un CRS",
             "arbitrariamente y no se ocultaron otras advertencias.",
             "Si aparecen advertencias [vect] fuera de CoordinateCleaner,",
             "requieren investigacion antes de certificar el procedimiento."),
           file.path(SAL,"AUDITORIA_ADVERTENCIAS_CRS.txt"))
logg("Inferencias internas de terra registradas en CC: ",CC_CRS_INFERENCIAS)

# Mapas ----
DIR_MAPAS <- file.path(DIR,"04_MAPAS")
dir.create(DIR_MAPAS,recursive=TRUE,showWarnings=FALSE)
# Tres clases excluyentes derivadas de la decisión secuencial.
PALETA <- c("FUERA_NATIVE_TO"="#E69F00",
            "OTRAS_EXCLUSIONES"="#C33F40",
            "ACEPTAR"="#24804A")
LEYENDAS <- c("FUERA_NATIVE_TO"="Fuera de Native to",
              "OTRAS_EXCLUSIONES"="Excluidas: demás criterios",
              "ACEPTAR"="Aceptadas: pasan a CLIM")
FILTROS$CLASE_MAPA <- ifelse(FILTROS$MOTIVO_PRINCIPAL=="FUERA_NATIVE_TO",
  "FUERA_NATIVE_TO",ifelse(FILTROS$DECISION_FINAL=="ACEPTAR",
  "ACEPTAR","OTRAS_EXCLUSIONES"))
FILTROS$TIPO_CLASIFICACION_MAPA <- rep("COINCIDE_CON_DECISION_SECUENCIAL",nrow(FILTROS))
stopifnot(all(FILTROS$CLASE_MAPA %in% names(PALETA)))
stopifnot(!any(FILTROS$CLASE_MAPA=="ACEPTAR" & FILTROS$DECISION_FINAL!="ACEPTAR"),
 !any(FILTROS$DECISION_FINAL=="ACEPTAR" & FILTROS$CLASE_MAPA!="ACEPTAR"))

# Incluir todas las clases en la leyenda.
hacer_mapa <- function(id,sp,dispositivo=c("png","pdf","rstudio")) {
  dispositivo <- match.arg(dispositivo)
  d <- FILTROS[FILTROS$ID_ESPECIE==id,,drop=FALSE]
  ok <- coord_validas(d$LONGITUD,d$LATITUD)
  d <- d[ok,,drop=FALSE]
  archivo <- file.path(DIR_MAPAS,paste0(id,"_OCURRENCIAS.",dispositivo))
  if(dispositivo=="png") grDevices::png(archivo,width=2000,height=1350,res=175)
  if(dispositivo=="pdf") grDevices::pdf(archivo,width=12,height=8)
  if(dispositivo!="rstudio") on.exit(grDevices::dev.off(),add=TRUE)
  if(nrow(d)) {
    xr<-range(d$LONGITUD); yr<-range(d$LATITUD)
    px<-max(1,(xr[2]-xr[1])*.08);py<-max(1,(yr[2]-yr[1])*.08)
    xr<-xr+c(-px,px);yr<-yr+c(-py,py)
  } else {
    xr<-c(-120,-30);yr<-c(-55,35)
  }
  graphics::plot(NA_real_,NA_real_,xlim=xr,ylim=yr,
       xlab="Longitud",ylab="Latitud",asp=1,axes=TRUE,
       main=paste0(id," | ",sp," | Clasificacion GBIF"))
  stopifnot(sf::st_crs(paises_mapa_4326)$epsg==4326L)
  graphics::plot(sf::st_geometry(paises_mapa_4326),add=TRUE,
                col="#F5F5F2",border="#B9C2C4",lwd=.45)
  # Dibujar aceptadas al final.
  for(estado in names(PALETA)) {
    z<-d[d$CLASE_MAPA==estado,,drop=FALSE]
    if(nrow(z)) graphics::points(z$LONGITUD,z$LATITUD,pch=16,cex=.43,col=PALETA[[estado]])
  }
  nclase<-vapply(names(PALETA),function(x)
       sum(d$CLASE_MAPA==x),integer(1))
  graphics::legend("bottomleft",
      legend=paste0(LEYENDAS[names(PALETA)]," (n=",nclase,")"),
      col=PALETA,pch=16,pt.cex=.95,bg="white",cex=.73,bty="o")
  graphics::mtext(paste0("Puntos con coordenadas validas: ",nrow(d),
    " | Sin coordenadas cartografiables: ",
    sum(FILTROS$ID_ESPECIE==id)-nrow(d)),
    side=1,line=3,cex=.75)
  invisible(nclase)
}
stopifnot(sf::st_crs(paises_mapa_4326)$epsg == 4326L,
          sf::st_crs(paises_geo)$epsg == WGS_CRS_OPERATIVO,
          sf::st_crs(wgs_m)$epsg == WGS_CRS_OPERATIVO)

# Exportación y metadatos ----
LEEME<-data.frame(ORDEN=1:16,
 TEMA=c("Objeto","Originales","Taxonomia","CoordinateCleaner",
 "CC.zer","CC.cap y CC.cen","CC.inst","CC.outliers","CC.gbf CC.con",
 "CC.sea","Otros criterios","Native to","WGSRPD y CRS","CC.equal",
 "Decision final","Mapas y balance"),
 CRITERIO=c(
 "Incluye solo las tres especies del artículo A1. CRUDO se conserva integro para ellas. 04_LIMPIO/LIMPIO.csv contiene solo ACEPTAR; M realiza deduplicacion espacial.",
 "ZIP originales, metadata y procedencia se preservan en 01_ORIGINALES.",
 "Coordenadas validas y distintas de (0,0) son condicion previa; Backbone GBIF: sinonimos por nombre aceptado; genero no se acepta.",
 "CoordinateCleaner se aplica tras verificar coordenadas y taxonomia; CC.inst excluye a 100 m incluso de forma aislada; CC.outliers se excluye de LIMPIO como atipico geografico sin presumir error probado.",
 "Solo longitud=0 Y latitud=0 se excluyen por regla (0,0). Latitud=0 o longitud=0 aisladas no excluyen por cero; CC.zeros se registra como diagnostico parcial. Las banderas CC_ZER_* solo generan alerta cuando son TRUE.",
 "CC.cap 10000 m y CC.cen 1000 m: exclusiones.",
 "CC.inst 100 m: excluye si devuelve FALSE, aunque sea la unica bandera. Se mantiene alerta y trazabilidad en DEPURACION.",
 "CC.outliers=FALSE: excluir de LIMPIO y documentar CC_OUTLIER_GEOGRAFICO; una alerta de atipicidad no prueba error de coordenadas ni identificacion. El crudo queda preservado.",
 "CC.gbf y CC.con excluyen conforme criterios acordados; fronteras diagnosticas.",
 "CC.sea: segunda comprobacion 1:10m para fallos o vacios de capa gruesa; FALSE a 10m es MAR y excluye; TRUE pasa; NA no verificable.",
 "Tercera etapa: establecimiento manejado/introducido excluido; indicio de cultivo se etiqueta como no verificable, no como error probado.",
 "Distribucion Native to: solo registros que superaron coordenadas, taxonomia, CC y otros criterios; incluye registros de todos los continentes.",
 "GBIF EPSG:4326; WGSRPD nativa de POWO verificada en EPSG:6933; geometrias ajenas irreparables no se fuerzan ni prueban ausencia nativa; se registran en auditoria.",
 "La alerta CC.equal se conserva solo si Native to y CC.con se comprueban; criterio condicional posterior no rescata errores previos.",
 "Resultado ACEPTAR/EXCLUIR segun GBIF. La aceptacion no garantiza disponibilidad BIO1-19 en WorldClim; M/AUD_BIO auditan las celdas originales sin alterar ubicaciones.",
 "Tres clases excluyentes en DEPURACION y mapas: FUERA_NATIVE_TO, OTRAS_EXCLUSIONES, ACEPTAR. Sin filtro América. GBIF.xlsx contiene solo ESPECIES, CRUDO, DEPURACION, RESUMEN y LEEME; auditorias extensas fuera del libro."))
# Referencias: 10.1111/2041-210X.13152; 10.1111/ecog.04960; 10.15468/doc-gg7h-s853.
AUDITORIA_SECUENCIA <- data.frame(
 ETAPA=c("CRUDO","COORDENADAS","TAXONOMIA","COORDINATECLEANER","OTROS_CRITERIOS","NATIVE_TO","ACEPTADAS"),
 N_ELEGIBLES=c(nrow(FILTROS),sum(FILTROS$FILTRO_COORDENADAS=="PASA"),
  sum(FILTROS$FILTRO_COORDENADAS=="PASA" & FILTROS$TAXONOMIA=="VERIFICADO"),
  sum(FILTROS$FILTRO_CC=="PASA"),
  sum(FILTROS$FILTRO_OTROS=="PASA"),sum(FILTROS$FILTRO_NATIVE_TO=="PASA"),
  nrow(ACEPTADAS)))
stopifnot(all(diff(AUDITORIA_SECUENCIA$N_ELEGIBLES)<=0L))
# Segunda intersección WGSRPD (EPSG:3857) para todas las aceptadas.
verificar_aceptadas_wgsrpd <- function(d,regiones,especies,wgs) {
 if(!nrow(d)) stop("Sin aceptadas: no puede certificarse CLIMA")
 w2 <- reparar_wgs_proyectado(wgs,3857L,"AUDITORIA_3857")
 stopifnot(sf::st_crs(w2)$epsg==3857L)
 informe<-list()
 for(j in seq_len(nrow(especies))) {
  sel<-which(d$ID_ESPECIE==especies$ID_ESPECIE[j])
  if(!length(sel)) next
  unidades<-unique(normal(unidades_native(especies$NATIVE_TO[j])))
  rs<-regiones[normal(regiones$POWO) %in% unidades & regiones$ESTADO %in% REG_OK,,drop=FALSE]
  if(length(unique(normal(rs$POWO)))!=length(unidades)) {
   stop("Distribucion POWO/WGSRPD incompleta en aceptadas: ",especies$ESPECIE[j])
  }
  ids<-which(w2$LEVEL3_COD %in% rs$WGSRPD_CODIGO)
  if(!length(ids)) stop("No hay poligonos nativos de auditoria: ",especies$ESPECIE[j])
  pts<-puntos(d$LONGITUD[sel],d$LATITUD[sel],3857)
  if(!isTRUE(sf::st_crs(pts)==sf::st_crs(w2))) stop("CRS no coincidentes en auditoria secundaria")
  ok<-lengths(sf::st_intersects(pts,w2[ids,,drop=FALSE],sparse=TRUE))>0L
  informe[[length(informe)+1L]]<-data.frame(ID_REGISTRO=d$ID_REGISTRO[sel],
   ESPECIE=especies$ESPECIE[j],CRS_CONTROL="EPSG:3857",EN_REGION_NATIVA=ok)
 }
 r<-do.call(rbind,informe)
 writecsv(r,"AUDITORIA_WGSRPD_INDEPENDIENTE")
 if(any(!r$EN_REGION_NATIVA)) stop("AUDITORIA ESPACIAL: ",sum(!r$EN_REGION_NATIVA),
   " aceptadas no intersectan regiones nativas en segunda proyeccion; ver CSV")
 logg("Auditoria independiente WGSRPD aprobada: ",nrow(r)," aceptadas")
 invisible(r)
}
verificar_aceptadas_wgsrpd(ACEPTADAS,regiones,especies,wgs)

# Campos de revisión: se conserva el esquema de DEPURACION.
for(campo in c("DECISION_MANUAL","FUENTE","JUSTIFICACION","FECHA"))
 FILTROS[[campo]] <- rep("",nrow(FILTROS))
stopifnot(nrow(FILTROS)==nrow(CRUDO),
          !anyDuplicated(FILTROS$ID_REGISTRO),
          identical(sort(as.character(FILTROS$ID_REGISTRO)),
                    sort(as.character(CRUDO$ID_REGISTRO))))

# Validar antes de publicar.
stopifnot(!any(qc$FALLO_CRITICO),
          nrow(CRUDO)==nrow(ACEPTADAS)+nrow(EXCLUIDAS),
          all(ACEPTADAS$ESTADO_GEOMETRIA_WGSRPD=="UNIDAD_NATIVA"))
stopifnot(identical(as.character(RESUMEN$ID_ESPECIE),names(OBJETIVO)),
          all(FILTROS$ID_ESPECIE %in% names(OBJETIVO)))
TABLAS <- list(ESPECIES=e_art,CRUDO=CRUDO,DEPURACION=FILTROS,RESUMEN=RESUMEN,
               LEEME=LEEME)

# Publicar mapas una vez aprobadas las auditorías espacial e histórica.
for(i in seq_len(nrow(especies))) {
 id<-especies$ID_ESPECIE[i];sp<-especies$ESPECIE[i]
 for(tipo in c("png","pdf")) {
   hacer_mapa(id,sp,tipo)
   f <- file.path(DIR_MAPAS,paste0(id,"_OCURRENCIAS.",tipo))
   if(!file.exists(f) || is.na(file.info(f)$size) || file.info(f)$size<=0)
    stop("Mapa no generado: ",f)
 }
 # Mostrar también en sesión interactiva.
 if(interactive()) {
   tryCatch(hacer_mapa(id,sp,"rstudio"),
     error=function(err) logg("PLOTS ",id,": ",conditionMessage(err)))
 }
}

# Respaldo opcional; ejecutar en una copia del proyecto para preservar la versión histórica.
if(file.exists(XLSX) && Sys.getenv("A1_RESPALDAR",unset="0")=="1") {
 backup<-file.path(DIR,paste0("GBIF_RESPALDO_",format(Sys.time(),"%Y%m%d_%H%M%S"),".xlsx"))
 if(!file.copy(XLSX,backup)) stop("No pudo crearse respaldo XLSX")
}
# Corregir dimensiones OOXML para lectores que dependen de <dimension>.
corregir_dimensiones_xlsx <- function(archivo, wb, tablas) {
 tmpdir<-tempfile("xlsx_dim_"); dir.create(tmpdir)
 nuevo<-tempfile(fileext=".xlsx")
 on.exit(unlink(c(tmpdir,nuevo),recursive=TRUE,force=TRUE),add=TRUE)
 utils::unzip(archivo,exdir=tmpdir)
 hojas<-names(wb)
 # Exigir correspondencia determinista de hojas y XML.
 rutas<-file.path(tmpdir,"xl","worksheets",paste0("sheet",seq_along(hojas),".xml"))
 if(!all(file.exists(rutas))) stop("El XLSX no usa rutas secuenciales de hojas; no corregir a ciegas")
 for(k in seq_along(hojas)) {
  nm<-hojas[k]
  nr<-nrow(tablas[[nm]])
  nc<-ncol(tablas[[nm]])
  fin<-paste0(openxlsx::int2col(max(1L,nc)),max(1L,nr+1L))
  b<-readLines(rutas[k],warn=FALSE,encoding="UTF-8")
  if(length(b)!=1L) stop("XML inesperado en ",nm)
  b2<-sub('<dimension ref="[^"]*"/>',paste0('<dimension ref="A1:',fin,'"/>'),b)
  if(!grepl('<dimension ref="[^"]*"/>',b)) stop("No hay dimension XML para ",nm)
  if(!identical(b,b2)) writeLines(b2,rutas[k],useBytes=TRUE)
 }
 # Reempaquetar todos los componentes y relaciones OOXML.
 files <- list.files(tmpdir,recursive=TRUE,all.files=TRUE,no..=TRUE,
                     include.dirs=FALSE)
 obligatorios <- c("[Content_Types].xml","_rels/.rels",
                   "xl/workbook.xml","xl/_rels/workbook.xml.rels")
 if(!all(obligatorios %in% files))
   stop("Faltan componentes OOXML al extraer: ",
        paste(setdiff(obligatorios,files),collapse=", "))
 wd_antes <- getwd()
 tryCatch({
   setwd(tmpdir)
   utils::zip(zipfile=nuevo,files=files,flags="-q")
 },finally=setwd(wd_antes))
 if(!file.exists(nuevo) || file.info(nuevo)$size<1000)
   stop("Fallo recreando XLSX con dimensiones corregidas")
 entradas <- utils::unzip(nuevo,list=TRUE)$Name
 if(!all(obligatorios %in% entradas))
   stop("ZIP generado sin relaciones obligatorias: ",
        paste(setdiff(obligatorios,entradas),collapse=", "))
 # Validar el archivo temporal independiente antes de reemplazar.
 for(nm in hojas) {
   leidos<-nrow(readxl::read_excel(nuevo,sheet=nm,col_types="list",.name_repair="minimal"))
   if(leidos!=nrow(tablas[[nm]])) stop("XLSX invalido en ",nm)
 }
 if(!file.copy(nuevo,archivo,overwrite=TRUE))
   stop("No se pudo reemplazar Excel temporal tras validacion")
 invisible(TRUE)
}
escribir_xlsx <- function(archivo,tablas) {
 wb<-openxlsx::createWorkbook()
 for(nm in names(tablas)) {
  openxlsx::addWorksheet(wb,nm)
  openxlsx::writeData(wb,nm,tablas[[nm]])
  openxlsx::freezePane(wb,nm,firstRow=TRUE)
 }
 stopifnot(identical(names(wb),names(tablas)))
 openxlsx::saveWorkbook(wb,archivo,overwrite=TRUE)
 corregir_dimensiones_xlsx(archivo,wb,tablas)
}
out_tmp<-file.path(DIR,"GBIF_EN_PREPARACION.xlsx")
escribir_xlsx(out_tmp,TABLAS)
if(!file.rename(out_tmp,XLSX)) {
 if(!file.copy(out_tmp,XLSX,overwrite=TRUE))
   stop("No fue posible publicar Excel validado; temporal: ",out_tmp)
 unlink(out_tmp)
}
stopifnot(all(c("[Content_Types].xml","_rels/.rels","xl/workbook.xml") %in%
                  utils::unzip(XLSX,list=TRUE)$Name))
stopifnot(setequal(readxl::excel_sheets(XLSX),
                   c("ESPECIES","CRUDO","DEPURACION","RESUMEN","LEEME")),
          identical(as.character(readxl::read_excel(XLSX,sheet="ESPECIES",
                   col_types="text")[[1]]),unname(OBJETIVO)),
          nrow(readxl::read_excel(XLSX,sheet="DEPURACION",col_types="list"))==nrow(FILTROS),
          nrow(readxl::read_excel(XLSX,sheet="CRUDO",col_types="list"))==nrow(CRUDO))
# LIMPIO conserva todas las aceptadas; M.R realiza la deduplicación.
LIMPIO <- ACEPTADAS
stopifnot(nrow(LIMPIO)==sum(FILTROS$DECISION_FINAL=="ACEPTAR"),
          all(LIMPIO$DECISION_FINAL=="ACEPTAR"),
          !anyDuplicated(LIMPIO$ID_REGISTRO),
          all(is.finite(LIMPIO$LONGITUD) & is.finite(LIMPIO$LATITUD)),
          !any(LIMPIO$CC_institutions %in% FALSE),
          !any(LIMPIO$CC_outliers %in% FALSE))
ARCH_CSV <- file.path(DIR_LIMPIO,"LIMPIO.csv")
TMP_CSV <- file.path(DIR_LIMPIO,"LIMPIO_en_preparacion.csv")
utils::write.csv(LIMPIO,TMP_CSV,row.names=FALSE,na="",fileEncoding="UTF-8",
                 quote=TRUE)
# Comprobar lectura del CSV en UTF-8 y decimal punto.
csv_leido <- utils::read.csv(TMP_CSV,header=TRUE,sep=",",dec=".",
                              fileEncoding="UTF-8",colClasses="character",
                              check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(nrow(csv_leido)==nrow(LIMPIO),
          identical(names(csv_leido),names(LIMPIO)),
          identical(as.character(csv_leido$ID_REGISTRO),as.character(LIMPIO$ID_REGISTRO)),
          all(csv_leido$DECISION_FINAL=="ACEPTAR"),
          isTRUE(all.equal(num(csv_leido$LONGITUD),LIMPIO$LONGITUD,tolerance=1e-12)),
          isTRUE(all.equal(num(csv_leido$LATITUD),LIMPIO$LATITUD,tolerance=1e-12)))
if(!file.copy(TMP_CSV,ARCH_CSV,overwrite=TRUE) ||
   !identical(unname(tools::md5sum(TMP_CSV)),unname(tools::md5sum(ARCH_CSV))))
 stop("No pudo publicarse LIMPIO.csv íntegro")
unlink(TMP_CSV)
writeLines(c("VALIDADO_SEGUN_REGLAS_AUTOMATIZADAS",
  paste("Version",VERSION),paste("Registros aceptados",nrow(ACEPTADAS)),
  "Coincidencia histórica de identificadores y coordenadas por especie: TRUE",
  paste("Presencias espaciales unicas (deduplicacion en M)",nrow(PRESENCIAS_UNICAS)),
  paste("LIMPIO CSV MD5",unname(tools::md5sum(ARCH_CSV))),
  "CSV: UTF-8; separador coma; decimal punto; sin deduplicar.",
  "Aptitud se refiere a reglas auditadas, no a certeza biologica absoluta."),
  file.path(SAL,"ESTADO_GBIF.txt"))
writeLines(c(paste("Version",VERSION),paste("Fecha",Sys.time()),
             paste("Especies",paste(names(OBJETIVO),OBJETIVO,collapse="; ")),
             paste("ZIP históricos",paste(REF$ID_ESPECIE,REF$DOWNLOAD_KEY,collapse="; ")),
             paste("WGSRPD SHA256",WGS_SHA),
             paste("R",R.version.string),
             paste("Paquetes",paste(paquetes,vapply(paquetes,function(x)
               as.character(packageVersion(x)),character(1)),collapse="; ")),
             "Filtros decisorios: coordenadas -> backbone -> CC -> otros -> Native to -> decision. Sin filtro America.",
             "NO presupone que una coordenada dentro de region nativa corresponda a arbol silvestre.",
              "No verificable se excluye por precaucion; NO se declara error probado.",
             "Export GBIF y LIMPIO validado; CSV coma, decimal punto, UTF-8; control WGSRPD en CRS secundario."),
 file.path(SAL,"EJECUCION.txt"))
message("GBIF COMPLETO | crudo=",nrow(CRUDO),
 " fueraNative=",sum(RESUMEN$FUERA_NATIVE_TO),
 " aceptadas=",nrow(ACEPTADAS)," pendientes=",nrow(PENDIENTES))
}
