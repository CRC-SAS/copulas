# -----------------------------------------------------------------------------#
# Descarga de eventos secos y humedos (SPI) desde la API del CRC-SAS y los
# guarda en el formato de entrada de 01_copulas.R.
#
# Uso (desde la raiz del repositorio):
#   Rscript scripts/descarga_eventos.R
#
# Configuracion: scripts/config_descarga_eventos.yml (crear a partir de
# scripts/config_descarga_eventos.yml.tmpl completando la clave de la API).
#
# Criterios:
#   - Estaciones: /estaciones/{pais}/{institucion} filtradas por tipo (C).
#   - Eventos: /eventos/{indice_configuracion_id}/{omm_id}/{tipo}/{umbral}/{duracion_minima}.
#   - Periodo: se conservan los eventos con fecha_inicio dentro de
#     [periodo$desde, periodo$hasta] (aunque terminen despues).
#   - intensidad y magnitud en valor absoluto (secos y humedos); minimo y
#     maximo conservan su signo original.
#   - conf_id = indice_configuracion_id, realizacion = 1 (serie observada),
#     referencia_* = fecha_*, numero_evento correlativo por estacion + tipo
#     luego del filtro por periodo.
# -----------------------------------------------------------------------------#

# -----------------------------------------------------------------------------#
# --- I. Inicializacion ----
# -----------------------------------------------------------------------------#

rm(list = objects())

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
})

# Ubicacion del script (para encontrar el archivo de configuracion)
args        <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir  <- if (length(script_file) == 1) dirname(normalizePath(script_file)) else file.path(getwd(), "scripts")
repo_dir    <- normalizePath(file.path(script_dir, ".."))

config <- config::get(file = file.path(script_dir, "config_descarga_eventos.yml"))

# Ignorar errores de certificado SSL (igual que los scripts de validacion)
httr::set_config(httr::config(ssl_verifypeer = 0L))

# GET autenticado, con reintentos ante errores transitorios (ej. HTTP 500).
# Devuelve un data frame (vacio si la respuesta no trae filas).
apiGET <- function(path) {
  url      <- glue::glue("{config$api$base_url}/{path}")
  response <- httr::RETRY("GET", url = url,
                          config = httr::authenticate(user = config$api$credentials$user,
                                                      password = config$api$credentials$password),
                          times = 5, pause_base = 2, quiet = TRUE)
  if (httr::status_code(response) != 200) {
    stop(glue::glue("HTTP {httr::status_code(response)} en {path}"))
  }
  data <- jsonlite::fromJSON(httr::content(response, as = "text", encoding = "UTF-8"))
  if (length(data) == 0) {
    return(tibble::tibble())
  }
  return(tibble::as_tibble(data))
}
# ------------------------------------------------------------------------------

# -----------------------------------------------------------------------------#
# --- II. Estaciones ----
# -----------------------------------------------------------------------------#

estaciones <- apiGET(glue::glue("estaciones/{config$estaciones$pais}/{config$estaciones$institucion}")) %>%
  dplyr::filter(tipo == config$estaciones$tipo) %>%
  dplyr::arrange(omm_id)
message(glue::glue("Estaciones {config$estaciones$institucion} ({config$estaciones$pais}) tipo {config$estaciones$tipo}: {nrow(estaciones)}"))
# ------------------------------------------------------------------------------

# -----------------------------------------------------------------------------#
# --- III. Descarga de eventos ----
# -----------------------------------------------------------------------------#

definiciones <- purrr::map_dfr(config$eventos, tibble::as_tibble)
consultas    <- tidyr::crossing(omm_id = estaciones$omm_id, definiciones)

resultados <- purrr::pmap(
  .l = consultas,
  .f = function(omm_id, tipo, umbral, duracion_minima) {
    path <- glue::glue("eventos/{config$indice_configuracion_id}/{omm_id}/{tipo}/{umbral}/{duracion_minima}")
    tryCatch({
      eventos <- apiGET(path)
      if (nrow(eventos) > 0) {
        eventos <- dplyr::mutate(eventos, omm_id = !!omm_id, tipo_evento = !!tipo)
      }
      list(eventos = eventos, error = NA_character_)
    }, error = function(e) {
      list(eventos = tibble::tibble(), error = conditionMessage(e))
    })
  }
)

errores <- consultas %>%
  dplyr::mutate(error = purrr::map_chr(resultados, "error")) %>%
  dplyr::filter(!is.na(error))
if (nrow(errores) > 0) {
  warning(glue::glue("{nrow(errores)} consultas fallaron:"), immediate. = TRUE)
  print(errores, n = Inf)
}

eventos_api <- purrr::map_dfr(resultados, "eventos")
# ------------------------------------------------------------------------------

# -----------------------------------------------------------------------------#
# --- IV. Conversion al formato de 01_copulas.R ----
# -----------------------------------------------------------------------------#

desde <- as.Date(config$periodo$desde)
hasta <- as.Date(config$periodo$hasta)

eventos <- eventos_api %>%
  dplyr::mutate(fecha_inicio = as.Date(fecha_inicio), fecha_fin = as.Date(fecha_fin)) %>%
  dplyr::filter(fecha_inicio >= desde, fecha_inicio <= hasta) %>%
  dplyr::arrange(omm_id, dplyr::desc(tipo_evento), fecha_inicio) %>%
  dplyr::group_by(omm_id, tipo_evento) %>%
  dplyr::mutate(numero_evento = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    station_id          = omm_id,
    tipo_evento,
    conf_id             = config$indice_configuracion_id,
    realizacion         = 1L,
    numero_evento,
    fecha_inicio,
    fecha_fin,
    referencia_comienzo = fecha_inicio,
    referencia_fin      = fecha_fin,
    duracion,
    intensidad          = abs(intensidad),
    magnitud            = abs(magnitud),
    minimo,
    maximo
  )

salida <- file.path(repo_dir, config$salida)
readr::write_csv(eventos, salida)

message(glue::glue("Eventos guardados en {salida}: {nrow(eventos)} ",
                   "(descargados {nrow(eventos_api)}, fuera de periodo {nrow(eventos_api) - nrow(eventos)})"))
print(dplyr::count(eventos, tipo_evento))
message(glue::glue("Estaciones con eventos: {dplyr::n_distinct(eventos$station_id)} de {nrow(estaciones)}"))
# ------------------------------------------------------------------------------
