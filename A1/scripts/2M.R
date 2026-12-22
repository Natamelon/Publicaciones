# 2M.R | A1 | Área accesible y elegibilidad climática
# Proceso original: 2026-10-26. Revisión editorial: 2026-12-22.
# CN10 = casco cóncavo + 10% de distancia geodésica máxima; M = CN10 terrestre.

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 900)
PAQ <- c("sf", "terra", "concaveman", "writexl", "readxl",
         "rnaturalearth", "rnaturalearthdata", "geosphere")
faltan <- PAQ[!vapply(PAQ, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Instala los paquetes faltantes: ", paste(faltan, collapse = ", "))

# Configuración ----
RAIZ <- path.expand(Sys.getenv("A1_RAIZ", unset = "~/Documents/Autónomo/A1"))
DIR_BIO <- path.expand(Sys.getenv("A1_BIOAMERICA", unset = "~/Documents/Insumos/bioamerica"))
OUT <- file.path(RAIZ, "M")
SUB <- c(G = "01_GEOMETRIAS", T = "02_DIAGNOSTICOS", P = "03_MAPAS")
ruta <- function(base, tipo, nombre) file.path(base, SUB[[tipo]], nombre)
gpkg <- function(id, tipo) paste0(id, "_", tipo, ".gpkg")
DEC <- "DECISION_POR_OCURRENCIA.csv"; MAN <- "ENTRADA_PARA_MOD.csv"; XLS <- "M_DIAGNOSTICO.xlsx"
CSV <- file.path(RAIZ, "GBIF", "04_LIMPIO", "LIMPIO.csv")
ESTADO <- file.path(OUT, "ESTADO_M.txt"); LOG <- file.path(OUT, "EJECUCION_M.txt")
VERSION <- "M-A1-2026-12-22-R2"
PREVUELO <- Sys.getenv("A1_PREVUELO", unset = "0") == "1"
FRACCION <- 0.10
# GEOS: recorte local NE10 sin errores topológicos de s2.
sf::sf_use_s2(FALSE)

# Referencias históricas: GBIF auditado y ODMAP consolidado A1, D_Data.
REF <- data.frame(
  ID_ESPECIE = c("SP001", "SP002", "SP003"),
  ESPECIE = c("Cariniana pyriformis", "Swietenia macrophylla", "Cedrela odorata"),
  N_GBIF = c(425L, 3328L, 14122L), N_XY = c(198L, 1590L, 9981L),
  N_MOD = c(198L, 1586L, 9963L),
  CN10_KM2 = c(377303.7143789347, 28419255.52239732, 41782487.76853613),
  M_KM2 = c(354711.4384355487, 15811418.30609358, 20773590.1620874),
  DIST_M = c(798961.8918203962, 8633428.262148246, 9167438.859175729))
ids <- REF$ID_ESPECIE
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
leer <- function(f) utils::read.csv(f, colClasses = "character", check.names = FALSE,
  fileEncoding = "UTF-8", na.strings = c("", "NA"), stringsAsFactors = FALSE)
escribir <- function(d, f) utils::write.csv(d, f, row.names = FALSE, na = "", fileEncoding = "UTF-8")
md5 <- function(f) unname(tools::md5sum(f))
logg <- function(...) {
  s <- paste0(..., collapse = "")
  message(s); if (!PREVUELO) cat(s, "\n", file = LOG, append = TRUE)
}
estado_ok <- function(f, esperado) {
  check(file.exists(f), paste("Falta:", f))
  s <- readLines(f, warn = FALSE)
  check(length(s) > 0L && s[1] == esperado, paste("Estado no válido:", f))
  s
}

# Entradas ----
check(file.exists(CSV), paste("Falta:", CSV))
estado_gbif <- estado_ok(file.path(RAIZ, "GBIF", "03_AUDITORIA", "ESTADO_GBIF.txt"),
                        "VALIDADO_SEGUN_REGLAS_AUTOMATIZADAS")
MD5_GBIF <- md5(CSV)
check(paste("LIMPIO CSV MD5", MD5_GBIF) %in% estado_gbif,
      "LIMPIO.csv no coincide con la salida validada de 1GBIF.R")
invisible(estado_ok(file.path(DIR_BIO, "ESTADO_BIOAMERICA.txt"), "BIOAMERICA_COMPLETO"))
datos <- leer(CSV)
req <- c("ID_REGISTRO", "ID_ESPECIE", "ESPECIE", "LONGITUD", "LATITUD", "DECISION_FINAL")
check(all(req %in% names(datos)), "Faltan columnas de LIMPIO.csv")
check(setequal(unique(datos$ID_ESPECIE), ids) && all(datos$DECISION_FINAL == "ACEPTAR") &&
      all(datos$ESPECIE == REF$ESPECIE[match(datos$ID_ESPECIE, ids)]) &&
      !anyNA(datos$ID_REGISTRO) && all(nzchar(datos$ID_REGISTRO)) &&
      !anyDuplicated(datos$ID_REGISTRO), "LIMPIO.csv: especies, decisiones o IDs inválidos")
datos$LONGITUD <- suppressWarnings(as.numeric(datos$LONGITUD))
datos$LATITUD <- suppressWarnings(as.numeric(datos$LATITUD))
check(all(is.finite(datos$LONGITUD) & abs(datos$LONGITUD) <= 180 &
          is.finite(datos$LATITUD) & abs(datos$LATITUD) <= 90 &
          !(datos$LONGITUD == 0 & datos$LATITUD == 0)), "Coordenadas inválidas")
# Mantener exactamente la primera ocurrencia por especie y XY.
datos_u <- datos[!duplicated(paste(datos$ID_ESPECIE, datos$LONGITUD, datos$LATITUD, sep = "|")), , drop = FALSE]
contar <- function(d) as.integer(table(factor(d$ID_ESPECIE, levels = ids)))
check(identical(contar(datos), REF$N_GBIF) && identical(contar(datos_u), REF$N_XY),
      "No se reproducen los conteos históricos GBIF / XY")

tifs <- list.files(DIR_BIO, pattern = "\\.(tif|tiff)$", full.names = TRUE,
                   recursive = TRUE, ignore.case = TRUE)
rutas_bio <- vapply(1:19, function(i) {
  h <- tifs[grepl(sprintf("(^|[^a-z0-9])bio_?%d([^0-9]|$)", i),
                  basename(tifs), ignore.case = TRUE, perl = TRUE)]
  check(length(h) == 1L, sprintf("BIO%d: %d TIFF (se requiere uno)", i, length(h)))
  h
}, character(1))
bio <- terra::rast(rutas_bio)
check(terra::nlyr(bio) == 19L && terra::is.lonlat(bio) &&
      all(abs(terra::res(bio) - 1/120) < 1e-6), "BIO1–19: se requiere resolución de 30 segundos de arco")
names(bio) <- paste0("BIO", 1:19)
geom <- sf::st_geometry; proy <- sf::st_transform; valida <- sf::st_make_valid
paises <- rnaturalearth::ne_countries(scale = 10, returnclass = "sf")
check(nrow(paises) > 0 && !is.na(sf::st_crs(paises)), "NE10 vacío o sin CRS")
paises_ll <- proy(paises, 4326)
limites <- lapply(geom(paises_ll), sf::st_bbox)

# Geometrías ----
limpiar <- function(g) {
  g <- valida(g)
  g[!sf::st_is_empty(g), , drop = FALSE]
}
tierra_local <- function(cn10) {
  bb <- sf::st_bbox(cn10)
  check(all(is.finite(as.numeric(bb))) && bb["xmax"] - bb["xmin"] < 180,
        "CN10 inválido o extensión superior a 180 grados")
  xx <- c(max(-180, bb["xmin"] - 3), min(180, bb["xmax"] + 3))
  yy <- c(max(-90, bb["ymin"] - 3), min(90, bb["ymax"] + 3))
  marco <- sf::st_bbox(c(xmin = xx[1], ymin = yy[1], xmax = xx[2], ymax = yy[2]), crs = sf::st_crs(4326))
  solapan <- vapply(limites, function(z) z["xmin"] <= xx[2] && z["xmax"] >= xx[1] &&
                     z["ymin"] <= yy[2] && z["ymax"] >= yy[1], logical(1))
  # Recortar antes de proyectar y unir para evitar franjas espurias.
  region <- limpiar(paises_ll[solapan, , drop = FALSE])
  check(nrow(region) > 0, "NE10 local vacío")
  region <- limpiar(suppressWarnings(sf::st_crop(region, marco)))
  eq <- limpiar(proy(region, 6933))
  check(nrow(eq) > 0, "NE10 local sin tierra en EPSG:6933")
  g <- valida(sf::st_union(geom(eq)))
  check(length(g) > 0 && !all(sf::st_is_empty(g)), "Unión terrestre vacía")
  list(eq = g, ll = region)
}
poligono <- function(g) {
  if (inherits(g, "sf")) g <- geom(g)
  g <- valida(g)
  if (any(sf::st_geometry_type(g) == "GEOMETRYCOLLECTION"))
    g <- sf::st_collection_extract(g, "POLYGON", warn = FALSE)
  g <- g[!sf::st_is_empty(g)]
  check(length(g) > 0, "Geometría vacía")
  sf::st_union(g)
}
max_dist <- function(ll, bloque = 150L) {
  n <- nrow(ll); check(n >= 2L, "Se requieren dos coordenadas")
  max(vapply(seq.int(1L, n, by = bloque), function(ini) {
    fin <- min(n, ini + bloque - 1L)
    max(geosphere::distm(ll[ini:fin, , drop = FALSE], ll[ini:n, , drop = FALSE],
                        fun = geosphere::distGeo), na.rm = TRUE)
  }, numeric(1)))
}
area <- function(g) if (!length(g) || all(sf::st_is_empty(g))) 0 else sum(as.numeric(sf::st_area(g))) / 1e6
inter <- function(a, b) suppressWarnings(sf::st_intersection(a, b))
dentro <- function(pts, g) lengths(sf::st_intersects(geom(pts), geom(g))) > 0
valida_geom <- function(g) all(sf::st_is_valid(g)) && !any(sf::st_is_empty(g)) &&
  all(is.finite(as.numeric(sf::st_bbox(g))))
puntos <- function(d) sf::st_as_sf(d, coords = c("LONGITUD", "LATITUD"), crs = 4326, remove = FALSE)

# Mapa diagnóstico (uno por especie).
mapa <- function(f, especie, base, terrestre, region, pts) {
  grDevices::png(f, width = 1800, height = 1500, res = 170)
  on.exit(grDevices::dev.off())
  bb <- sf::st_bbox(base); mx <- max(1, 0.05 * (bb["xmax"] - bb["xmin"]))
  my <- max(1, 0.05 * (bb["ymax"] - bb["ymin"]))
  c1 <- grDevices::adjustcolor("khaki1", 0.50); c2 <- grDevices::adjustcolor("darkseagreen3", 0.55)
  plot(geom(region), xlim = c(max(-180, bb["xmin"] - mx), min(180, bb["xmax"] + mx)),
       ylim = c(max(-90, bb["ymin"] - my), min(90, bb["ymax"] + my)), col = "gray95",
       border = "gray70", main = paste0(especie, " - CN10 y CN10 terrestre"), axes = TRUE)
  plot(geom(base), add = TRUE, col = c1, border = "darkgoldenrod3", lwd = 2)
  plot(geom(terrestre), add = TRUE, col = c2, border = "darkgreen", lwd = 2)
  plot(geom(pts), add = TRUE, pch = 16, col = "firebrick3", cex = 0.45)
  graphics::legend("bottomleft", c("CN10 (buffer)", "CN10 terrestre", "Presencias"),
     fill = c(c1, c2, NA), border = c("darkgoldenrod3", "darkgreen", NA),
     pch = c(NA, NA, 16), col = c("darkgoldenrod3", "darkgreen", "firebrick3"), bty = "n")
}

# Ejecución: el prevuelo reproduce SP001 sin publicar salidas.
ejecutar <- function() {
  carpetas <- if (PREVUELO) OUT else c(OUT, file.path(OUT, SUB))
  for (d in carpetas) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    check(file.access(d, 2L) == 0L, paste("Carpeta no escribible:", d))
  }
  prev <- if (file.exists(ruta(OUT, "T", DEC))) leer(ruta(OUT, "T", DEC)) else NULL
  if (!PREVUELO) {
    writeLines(c("EN_PROCESO_NO_VALIDADO", VERSION), ESTADO)
    writeLines(c(VERSION, paste("Inicio:", Sys.time()), R.version.string,
      paste(PAQ, vapply(PAQ, function(p) as.character(utils::packageVersion(p)), character(1))),
      paste("MD5 LIMPIO:", MD5_GBIF), paste("BIO", 1:19, rutas_bio)), LOG)
  }
  tmp <- tempfile("M_en_preparacion_", tmpdir = OUT); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  for (d in file.path(tmp, SUB)) dir.create(d)
  indices <- if (PREVUELO) 1L else seq_along(ids)
  resumen <- contrato <- vector("list", length(indices))
  for (i in indices) {
    id <- ids[i]; especie <- REF$ESPECIE[i]; d <- datos_u[datos_u$ID_ESPECIE == id, , drop = FALSE]
    logg(id, " / ", especie, " | XY=", nrow(d))
    pts <- puntos(d)
    aeqd <- sprintf("+proj=aeqd +lat_0=%.8f +lon_0=%.8f +datum=WGS84 +units=m +no_defs",
                     median(d$LATITUD), median(d$LONGITUD))
    pa <- proy(pts, aeqd)
    check(nrow(unique(as.data.frame(sf::st_coordinates(pa)))) >= 3L, paste(id, "puntos insuficientes"))
    dist <- max_dist(as.matrix(d[, c("LONGITUD", "LATITUD")]))
    check(is.finite(dist) && dist > 0, paste(id, "distancia inválida"))
    casco <- poligono(concaveman::concaveman(pa, concavity = 2, length_threshold = 0))
    cn <- poligono(sf::st_buffer(casco, dist = FRACCION * dist))
    base <- proy(sf::st_sf(geometry = cn), 4326)
    tierra <- tierra_local(base)
    terr <- poligono(inter(valida(proy(sf::st_sf(geometry = cn), 6933)), tierra$eq))
    terrestre <- proy(sf::st_sf(geometry = terr), 4326)
    check(valida_geom(terrestre), paste(id, "M terrestre inválida"))
    pe <- proy(pts, 6933); be <- proy(base, 6933)
    te <- proy(terrestre, 6933)
    extra <- area(suppressWarnings(sf::st_difference(terr, geom(be))))
    check(is.finite(extra) && extra < 0.01, paste(id, "área fuera de CN10:", extra))
    dc <- dentro(pe, be); dt <- dentro(pe, te); en_tierra <- dentro(pe, tierra$eq)
    check(all(dc), paste(id, "CN10 omite presencias"))
    vals <- terra::extract(bio, terra::vect(pts))
    check(nrow(vals) == nrow(d) && ncol(vals) == 20L, paste(id, "extracción BIO inválida"))
    mat <- as.matrix(vals[, -1, drop = FALSE]); nb <- rowSums(is.finite(mat))
    falt <- apply(!is.finite(mat), 1, function(z) paste(names(bio)[z], collapse = ";"))
    apto <- nb == 19L & dt & en_tierra
    motivo <- ifelse(!en_tierra, "FUERA_DE_TIERRA", ifelse(!dt, "FUERA_DE_CN10_TERRESTRE",
                ifelse(nb != 19L, "PREDICTORES_BIO_INCOMPLETOS", "APTO_CN10_TERRESTRE_BIO19")))
    ab <- area(be); at <- area(te)
    a_tierra <- min(ab, max(0, area(valida(inter(valida(be), tierra$eq)))))
    # Tolerancias de reproducción: 0,01 km² y 0,01 m; conteos exactos.
    check(sum(apto) == REF$N_MOD[i] && abs(ab - REF$CN10_KM2[i]) < 0.01 &&
          abs(at - REF$M_KM2[i]) < 0.01 && abs(dist - REF$DIST_M[i]) < 0.01,
          paste(id, "DIFERENCIA HISTÓRICA: candidatas", sum(apto), "CN10", ab, "M", at, "distancia", dist))
    for (k in c("CN10", "CN10_TERRESTRE")) {
      g <- if (k == "CN10") base else terrestre
      nombre <- gpkg(id, k); archivo <- ruta(tmp, "G", nombre)
      sf::st_write(sf::st_sf(ID_ESPECIE = id, ESPECIE = especie, M = k, geometry = g$geometry),
                   archivo, quiet = TRUE)
      rec <- sf::st_read(archivo, quiet = TRUE)
      check(nrow(rec) == 1L && sf::st_crs(rec) == sf::st_crs(4326) && valida_geom(rec),
            paste(id, "GPKG inválido"))
      old <- ruta(OUT, "G", nombre)
      if (file.exists(old)) {
        dif <- area(suppressWarnings(sf::st_sym_difference(
          poligono(proy(sf::st_read(old, quiet = TRUE), 6933)), poligono(proy(rec, 6933)))))
        check(dif < 0.01, paste(id, k, "difiere de la geometría histórica (km²):", dif))
        logg(id, " ", k, " | geometría histórica coincidente; diferencia km²=", dif)
      } else logg(id, " ", k, " | sin GPKG histórico local")
    }
    mapa(ruta(tmp, "P", paste0(id, "_M_TERRESTRE.png")), especie, base, terrestre, tierra$ll, pts)
    resumen[[i]] <- data.frame(ID_ESPECIE = id, ESPECIE = especie,
      N_PRESENCIAS_UNICAS = nrow(d), N_APTAS_MOD = sum(apto), N_NO_APTAS_MOD = sum(!apto),
      AREA_CN10_KM2 = ab, AREA_CN10_TERRESTRE_KM2 = at, AREA_MARINA_EXCLUIDA_KM2 = max(0, ab - at),
      AREA_TERRESTRE_DENTRO_CN10_KM2 = a_tierra, DIST_MAX_GEODESICA_M = dist, BUFFER_M = FRACCION * dist)
    contrato[[i]] <- data.frame(d[, c("ID_ESPECIE", "ESPECIE", "ID_REGISTRO", "LONGITUD", "LATITUD")],
      DENTRO_CN10 = dc, DENTRO_CN10_TERRESTRE = dt,
      EN_TIERRA_NE10 = en_tierra, N_BIO_DISPONIBLES = nb, BIO_FALTANTES = falt,
      APTO_CALIBRACION_BIO19_CN10_TERRESTRE = apto, MOTIVO_DECISION = motivo, LIMPIO_CSV_MD5 = MD5_GBIF)
    logg(id, " | histórico OK | candidatas=", sum(apto), " | no aptas=", sum(!apto))
  }
  res <- do.call(rbind, resumen); dec <- do.call(rbind, contrato)
  check(nrow(dec) == sum(REF$N_XY[indices]) && !anyDuplicated(dec$ID_REGISTRO) &&
        all(dec$APTO_CALIBRACION_BIO19_CN10_TERRESTRE ==
          (dec$DENTRO_CN10_TERRESTRE & dec$EN_TIERRA_NE10 & dec$N_BIO_DISPONIBLES == 19L)), "Contrato inconsistente")
  if (!is.null(prev)) {
    previo <- prev[prev$ID_ESPECIE %in% ids[indices], , drop = FALSE]
    cols <- setdiff(names(dec), c("LONGITUD", "LATITUD", "LIMPIO_CSV_MD5"))
    check(all(c(cols, "LONGITUD", "LATITUD") %in% names(previo)) && nrow(previo) == nrow(dec),
          "Contrato histórico incompatible; no se reemplazan las salidas")
    norm <- function(v) { v <- as.character(v); v[is.na(v)] <- ""; v }
    check(all(vapply(cols, function(k) identical(norm(previo[[k]]), norm(dec[[k]])), logical(1))) &&
          all(abs(as.numeric(previo$LONGITUD) - dec$LONGITUD) <= 1e-10) &&
          all(abs(as.numeric(previo$LATITUD) - dec$LATITUD) <= 1e-10),
          "Diferencia respecto a decisiones u orden histórico; no se reemplazan las salidas")
    logg("Contrato histórico: IDs, orden, coordenadas y decisiones coincidentes")
  } else logg("Sin contrato histórico local; validación mediante referencias ODMAP")
  escribir(dec, ruta(tmp, "T", DEC))
  m <- data.frame(ID_ESPECIE = res$ID_ESPECIE, ESPECIE = res$ESPECIE, M_OPERATIVA = "CN10_TERRESTRE",
    GPKG_CN10 = ruta(OUT, "G", gpkg(res$ID_ESPECIE, "CN10")),
    GPKG_CN10_TERRESTRE = ruta(OUT, "G", gpkg(res$ID_ESPECIE, "CN10_TERRESTRE")),
    N_CANDIDATAS_MOD = res$N_APTAS_MOD, LIMPIO_CSV_MD5 = MD5_GBIF, ARCHIVO_DECISIONES = ruta(OUT, "T", DEC))
  for (i in 1:19) m[[paste0("RUTA_BIO", i)]] <- rutas_bio[i]
  escribir(m, ruta(tmp, "T", MAN))
  leeme <- data.frame(CONCEPTO = c("CN10", "M", "APTITUD_MOD"),
    DESCRIPCION = c("Casco cóncavo (2; 0) + buffer de 10% de distancia geodésica máxima.",
      "CN10 intersectado con tierra NE10; recorte local WGS84 e intersección EPSG:6933.",
      "Tierra y M; BIO1–19 completas en las coordenadas originales."))
  xlsx <- file.path(tmp, XLS)
  writexl::write_xlsx(list(RESUMEN_M = res, LEEME = leeme), xlsx)
  check(nrow(readxl::read_excel(xlsx, sheet = "RESUMEN_M")) == nrow(res) &&
        identical(leer(ruta(tmp, "T", DEC))$ID_REGISTRO, dec$ID_REGISTRO) &&
        identical(leer(ruta(tmp, "T", MAN))$ID_ESPECIE, res$ID_ESPECIE), "Fallo de lectura de salidas")
  f <- list.files(tmp, recursive = TRUE)
  check(length(f) == 3L * length(indices) + 3L && all(file.info(file.path(tmp, f))$size > 0), "Salidas incompletas")
  if (PREVUELO) {
    message("PREVUELO M CORRECTO: SP001 reproducida; GBIF, BIO, geometrías y salidas verificados.")
    message("Para ejecutar: Sys.unsetenv('A1_PREVUELO'); source(file.choose(), encoding='UTF-8')")
    return(invisible(NULL))
  }
  # Publicar solo tras los controles; rutas de MOD sin cambios.
  origen <- file.path(tmp, f); dest <- file.path(OUT, f)
  check(all(file.copy(origen, dest, overwrite = TRUE)) && identical(md5(origen), md5(dest)), "Fallo de publicación")
  writeLines(c("CN10_TERRESTRE_Y_CONTRATO_MOD_GENERADOS", paste("Version:", VERSION),
    paste("Especies:", nrow(res)), paste("Coordenadas unicas:", nrow(datos_u)),
    paste("Candidatas MOD:", sum(res$N_APTAS_MOD)), paste("No aptas MOD:", sum(res$N_NO_APTAS_MOD)),
    paste("MD5 LIMPIO:", MD5_GBIF), "Referencias históricas ODMAP: TRUE",
    paste("Contrato histórico local:", if (is.null(prev)) "NO DISPONIBLE" else "TRUE")), ESTADO)
  logg("M COMPLETO | XY=", nrow(datos_u), " candidatas=", sum(res$N_APTAS_MOD),
       " no aptas=", sum(res$N_NO_APTAS_MOD))
}

ejecutar()
