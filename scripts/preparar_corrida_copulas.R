# -----------------------------------------------------------------------------#
# Genera los YAML temporales (parametros y archivos) para UNA corrida de
# 01_copulas.R sobre un tipo de evento. Lo invoca scripts/correr_copulas.sh.
#
# Uso:
#   Rscript scripts/preparar_corrida_copulas.R <eventos.csv> <parametros_base.yml> \
#     <archivos_base.yml> <tipo_evento> <idc> <estaciones|""> <params_salida.yml> <archivos_salida.yml> \
#     [<nombres.csv>]
#
# - eventos.csv: ruta relativa a la raiz del repo (debe estar dentro de data/).
# - ubicaciones: estaciones del tipo_evento con al menos
#   min_cantidad_valores_ajuste_univariado eventos (mismo filtro de conf_id,
#   realizacion y duracion_minima que aplica 01_copulas.R). Si se indica una
#   lista de estaciones (separadas por coma), se usa esa lista y se avisa cuales
#   no llegan al minimo.
# - nombres.csv (opcional): CSV con columnas omm_id y nombre (ej. el que genera
#   scripts/descarga_eventos.R con salida_estaciones). Sin el, o para las
#   estaciones que no figuran, el nombre queda "Estacion <id>".
# - Los YAML se editan como texto (no se re-serializan) para conservar los
#   comentarios del archivo base.
# -----------------------------------------------------------------------------#

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(8, 9)) {
  stop("Uso: preparar_corrida_copulas.R <eventos.csv> <parametros_base.yml> <archivos_base.yml> ",
       "<tipo_evento> <idc> <estaciones|\"\"> <params_salida.yml> <archivos_salida.yml> [<nombres.csv>]")
}
archivo_eventos  <- args[1]
parametros_base  <- args[2]
archivos_base    <- args[3]
tipo             <- args[4]
idc              <- args[5]
estaciones_arg   <- args[6]
params_salida    <- args[7]
archivos_salida  <- args[8]
archivo_nombres  <- if (length(args) == 9 && nzchar(args[9])) args[9] else NA_character_

if (!startsWith(archivo_eventos, "data/")) {
  stop("El archivo de eventos debe estar dentro de data/ (01_copulas.R lo lee relativo a dir$data): ", archivo_eventos)
}

params     <- yaml::read_yaml(parametros_base)
conf_ids   <- vapply(utils::tail(params$configuraciones.eventos, -1), function(f) as.numeric(f[[1]]), numeric(1))
min_n      <- if (is.null(params$min_cantidad_valores_ajuste_univariado)) 30 else params$min_cantidad_valores_ajuste_univariado

conteo <- data.table::fread(archivo_eventos) %>%
  dplyr::filter(conf_id %in% conf_ids,
                realizacion <= params$n.realizaciones,
                tipo_evento == tipo,
                duracion >= params$eventos$duracion_minima) %>%
  dplyr::count(station_id, name = "n_eventos")

if (nrow(conteo) == 0) {
  stop(glue::glue("No hay eventos de tipo '{tipo}' en {archivo_eventos} para conf_id {paste(conf_ids, collapse = ',')}"))
}

if (nzchar(estaciones_arg)) {
  pedidas <- as.integer(strsplit(estaciones_arg, ",")[[1]])
  sin_datos <- setdiff(pedidas, conteo$station_id)
  if (length(sin_datos) > 0) {
    stop("Estaciones sin eventos de tipo '", tipo, "': ", paste(sin_datos, collapse = ", "))
  }
  seleccion <- dplyr::filter(conteo, station_id %in% pedidas)
  bajo_minimo <- dplyr::filter(seleccion, n_eventos < min_n)
  if (nrow(bajo_minimo) > 0) {
    warning("Estaciones con menos de ", min_n, " eventos (el ajuste univariado dara NA): ",
            paste(glue::glue("{bajo_minimo$station_id} (n={bajo_minimo$n_eventos})"), collapse = ", "),
            immediate. = TRUE)
  }
} else {
  seleccion <- dplyr::filter(conteo, n_eventos >= min_n)
  if (nrow(seleccion) == 0) {
    stop(glue::glue("Ninguna estacion tiene al menos {min_n} eventos de tipo '{tipo}'"))
  }
}
seleccion <- dplyr::arrange(seleccion, station_id) %>% dplyr::mutate(nombre = glue::glue("Estacion {station_id}"))
if (!is.na(archivo_nombres)) {
  nombres <- data.table::fread(archivo_nombres, encoding = "UTF-8") %>%
    dplyr::transmute(station_id = as.integer(omm_id), nombre_real = trimws(nombre))
  seleccion <- seleccion %>%
    dplyr::left_join(nombres, by = "station_id") %>%
    dplyr::mutate(nombre = dplyr::coalesce(gsub('"', "'", nombre_real), as.character(nombre))) %>%
    dplyr::select(-nombre_real)
}

# --- YAML de parametros: ubicaciones y tipo de evento ---
texto <- readLines(parametros_base, encoding = "UTF-8")
inicio <- which(texto == "ubicaciones:")
if (length(inicio) != 1) stop("No se encontro el bloque 'ubicaciones:' en ", parametros_base)
fin <- inicio
while (fin + 1 <= length(texto) && grepl("^  - \\{", texto[fin + 1])) fin <- fin + 1
bloque <- c("ubicaciones:",
            glue::glue('  - {{ id: "{seleccion$station_id}", nombre: "{seleccion$nombre}" }}'))
texto <- c(texto[seq_len(inicio - 1)], bloque, texto[-seq_len(fin)])

linea_tipo <- grep('^  tipo: ".*"', texto)
if (length(linea_tipo) < 1) stop("No se encontro 'eventos.tipo' en ", parametros_base)
texto[linea_tipo[1]] <- glue::glue('  tipo: "{tipo}"')
writeLines(texto, params_salida, useBytes = TRUE)

# --- YAML de archivos: eventos e identificador de corrida ---
texto <- readLines(archivos_base, encoding = "UTF-8")
linea_idc <- grep("^identificador_corrida: &idc ", texto)
linea_ev  <- grep("^eventos_identificados: ", texto)
if (length(linea_idc) != 1 || length(linea_ev) != 1) {
  stop("No se encontraron identificador_corrida / eventos_identificados en ", archivos_base)
}
texto[linea_idc] <- glue::glue('identificador_corrida: &idc "{idc}"')
texto[linea_ev]  <- glue::glue('eventos_identificados: "{sub("^data/", "", archivo_eventos)}"')
writeLines(texto, archivos_salida, useBytes = TRUE)

message(glue::glue("{tipo}: {nrow(seleccion)} estaciones (minimo {min_n} eventos), ",
                   "eventos por estacion entre {min(seleccion$n_eventos)} y {max(seleccion$n_eventos)}"))
