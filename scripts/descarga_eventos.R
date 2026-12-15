# -----------------------------------------------------------------------------#
# Identificacion de eventos secos y humedos (SPI) a partir de los valores del
# indice que provee la API del CRC-SAS, y guardado en el formato de entrada de
# 01_copulas.R.
#
# Uso (desde la raiz del repositorio):
#   Rscript scripts/descarga_eventos.R
#
# Configuracion: scripts/config_descarga_eventos.yml (crear a partir de
# scripts/config_descarga_eventos.yml.tmpl completando la clave de la API).
#
# Por que no se usa el servicio /eventos de la API:
#   identificarEventos (crcssa, lib/R/IndiceSequia.R) numera los eventos con un
#   rle() sobre la duracion de cada pentada DESPUES de quedarse solo con las
#   pentadas que forman eventos. Dos eventos consecutivos con la misma duracion
#   quedan con el mismo numero y se fusionan en una fila (fecha_inicio del
#   primero, fecha_fin del ultimo, magnitud = suma de todos, duracion = la de
#   uno solo). Por eso los eventos se identifican aca, con la misma logica que
#   la API salvo la numeracion, a partir de /indices_sequia_valores.
#   Con comparar_con_api: true se descarga tambien /eventos y se compara.
#
# Criterios (iguales a la API):
#   - Valores del indice con metodo_imputacion_id = 0, ordenados por ano y pentada.
#   - Un NA aislado (con antecesor y sucesor no NA) se interpola linealmente.
#   - seco: indice <= umbral; humedo: indice >= umbral. Un NA corta el evento.
#   - Eventos con al menos duracion_minima pentadas.
#   - fecha_inicio: inicio de la primera pentada; fecha_fin: fin de la ultima.
#   - intensidad = media, magnitud = suma, minimo/maximo del indice en el evento.
# Criterios propios:
#   - Estaciones: /estaciones/{pais}/{institucion} filtradas por tipo (C).
#   - Periodo: se conservan los eventos con fecha_inicio dentro de
#     [periodo$desde, periodo$hasta] (aunque terminen despues).
#   - intensidad y magnitud en valor absoluto (secos y humedos); minimo y
#     maximo conservan su signo original.
#   - conf_id = indice_configuracion_id, realizacion = 1 (serie observada),
#     referencia_* = fecha_*, numero_evento correlativo por estacion + tipo
#     luego del filtro por periodo.
#   - Si se define salida_estaciones, se guardan tambien las estaciones
#     (omm_id, nombre, provincia, coordenadas) para los nombres de los graficos.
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
comparar_con_api <- isTRUE(config$comparar_con_api)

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

# Fechas de pentada (mismas definiciones que crcssa, lib/R/FechaUtils.R):
# 6 pentadas por mes, la 6ta termina el ultimo dia del mes.
FechaInicioPentada <- function(pentada_ano, ano) {
  pentada_mes <- ((pentada_ano - 1) %% 6) + 1
  mes         <- ((pentada_ano - 1) %/% 6) + 1
  as.Date(sprintf("%d-%02d-%02d", ano, mes, 1 + 5 * (pentada_mes - 1)))
}
FechaFinPentada <- function(pentada_ano, ano) {
  inicio      <- FechaInicioPentada(pentada_ano, ano)
  pentada_mes <- ((pentada_ano - 1) %% 6) + 1
  dplyr::if_else(pentada_mes < 6, inicio + 4, lubridate::ceiling_date(inicio, "month") - 1)
}

# Identifica los eventos de una estacion. valores: ano, pentada_fin, valor_indice
# (ya ordenados y con los NA aislados interpolados en valor_indice_ajustado).
IdentificarEventos <- function(valores, tipo, umbral, duracion_minima) {
  v <- valores$valor_indice_ajustado
  cumple <- !is.na(v) & !is.nan(v) & if (tipo == "seco") v <= umbral else v >= umbral
  # Numeracion de rachas sobre la serie completa: cada cambio de cumple/no cumple
  # abre una racha nueva (aca esta la diferencia con la API).
  racha <- cumsum(c(TRUE, utils::head(cumple, -1) != utils::tail(cumple, -1)))
  pentadas <- valores %>%
    dplyr::mutate(cumple = cumple, racha = racha) %>%
    dplyr::filter(cumple) %>%
    dplyr::group_by(racha) %>%
    dplyr::filter(dplyr::n() >= duracion_minima)
  if (nrow(pentadas) == 0) {
    return(tibble::tibble())
  }
  pentadas %>%
    dplyr::summarise(fecha_inicio = min(FechaInicioPentada(pentada_fin, ano)),
                     fecha_fin    = max(FechaFinPentada(pentada_fin, ano)),
                     intensidad   = mean(valor_indice_ajustado),
                     magnitud     = sum(valor_indice_ajustado),
                     duracion     = dplyr::n(),
                     minimo       = min(valor_indice_ajustado),
                     maximo       = max(valor_indice_ajustado),
                     .groups = "drop") %>%
    dplyr::select(-racha)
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
# --- III. Valores del indice e identificacion de eventos ----
# -----------------------------------------------------------------------------#

definiciones <- purrr::map_dfr(config$eventos, tibble::as_tibble)
conf_id      <- config$indice_configuracion_id
# Serie completa: los eventos se identifican sobre toda la serie y el periodo
# se aplica despues (sobre fecha_inicio), igual que con /eventos.
fecha_hasta  <- format(Sys.Date(), "%Y-%m-%dT00:00:00")

resultados <- purrr::map(
  .x = estaciones$omm_id,
  .f = function(omm_id) {
    tryCatch({
      valores <- apiGET(glue::glue("indices_sequia_valores/{conf_id}/{omm_id}/1900-01-01T00:00:00/{fecha_hasta}"))
      eventos <- tibble::tibble()
      # Si todos los valores son nulos, el JSON no trae la columna valor_indice
      if (!"valor_indice" %in% colnames(valores)) {
        valores <- tibble::tibble()
      }
      if (nrow(valores) > 0) {
        valores <- valores %>%
          dplyr::filter(metodo_imputacion_id == 0) %>%
          dplyr::arrange(ano, pentada_fin) %>%
          dplyr::mutate(anterior  = dplyr::lag(valor_indice),
                        siguiente = dplyr::lead(valor_indice),
                        valor_indice_ajustado = dplyr::if_else(
                          is.na(valor_indice) & !is.na(anterior) & !is.na(siguiente),
                          (anterior + siguiente) / 2, valor_indice))
        eventos <- purrr::pmap_dfr(definiciones, function(tipo, umbral, duracion_minima) {
          IdentificarEventos(valores, tipo, umbral, duracion_minima) %>%
            dplyr::mutate(tipo_evento = tipo, .before = 1)
        }) %>% dplyr::mutate(omm_id = !!omm_id, .before = 1)
      }
      api <- tibble::tibble()
      if (comparar_con_api) {
        api <- purrr::pmap_dfr(definiciones, function(tipo, umbral, duracion_minima) {
          e <- apiGET(glue::glue("eventos/{conf_id}/{omm_id}/{tipo}/{umbral}/{duracion_minima}"))
          if (nrow(e) > 0) e <- dplyr::mutate(e, tipo_evento = tipo)
          e
        })
      }
      list(eventos = eventos, api = api, n_valores = nrow(valores), error = NA_character_)
    }, error = function(e) {
      list(eventos = tibble::tibble(), api = tibble::tibble(), n_valores = NA_integer_,
           error = conditionMessage(e))
    })
  }
)

errores <- tibble::tibble(omm_id = estaciones$omm_id,
                          error  = purrr::map_chr(resultados, "error")) %>%
  dplyr::filter(!is.na(error))
if (nrow(errores) > 0) {
  warning(glue::glue("{nrow(errores)} estaciones fallaron:"), immediate. = TRUE)
  print(errores, n = Inf)
}
sin_valores <- sum(purrr::map_int(resultados, ~ dplyr::coalesce(as.integer(.x$n_valores), -1L)) == 0)
message(glue::glue("Estaciones sin valores del indice (configuracion {conf_id}): {sin_valores}"))

eventos_identificados <- purrr::map_dfr(resultados, "eventos")
# ------------------------------------------------------------------------------

# -----------------------------------------------------------------------------#
# --- IV. Comparacion con /eventos de la API (opcional) ----
# -----------------------------------------------------------------------------#

if (comparar_con_api) {
  api <- purrr::map_dfr(resultados, "api") %>%
    dplyr::mutate(fecha_inicio = as.Date(fecha_inicio), fecha_fin = as.Date(fecha_fin),
                  fusionado = abs(magnitud / (intensidad * duracion) - 1) > 0.01)
  clave <- c("omm_id", "tipo_evento", "fecha_inicio", "fecha_fin", "duracion")
  no_fusionados <- dplyr::filter(api, !fusionado)
  comparacion   <- dplyr::inner_join(no_fusionados, eventos_identificados, by = clave, suffix = c("_api", ""))
  sin_par <- dplyr::anti_join(no_fusionados, eventos_identificados, by = clave)
  if (nrow(sin_par) > 0) {
    message("Eventos no fusionados de la API sin equivalente propio:")
    print(sin_par, n = Inf, width = Inf)
  }
  dif_max <- with(comparacion, max(abs(c(intensidad_api - intensidad, magnitud_api - magnitud,
                                        minimo_api - minimo, maximo_api - maximo))))
  # Eventos fusionados: los eventos propios contenidos entre su fecha_inicio y fecha_fin
  fusionados <- dplyr::filter(api, fusionado)
  contenidos <- fusionados %>%
    dplyr::select(omm_id, tipo_evento, f_ini = fecha_inicio, f_fin = fecha_fin, magnitud_api = magnitud) %>%
    dplyr::inner_join(eventos_identificados, by = c("omm_id", "tipo_evento"), relationship = "many-to-many") %>%
    dplyr::filter(fecha_inicio >= f_ini, fecha_fin <= f_fin) %>%
    dplyr::group_by(omm_id, tipo_evento, f_ini) %>%
    dplyr::summarise(n = dplyr::n(), magnitud_api = dplyr::first(magnitud_api),
                     magnitud = sum(magnitud), .groups = "drop")
  message(glue::glue(
    "Comparacion con /eventos: {nrow(api)} filas de la API, {nrow(fusionados)} fusionadas.\n",
    "  No fusionadas: {nrow(comparacion)} de {nrow(no_fusionados)} coinciden en fechas y duracion ",
    "(dif. maxima en intensidad/magnitud/minimo/maximo: {signif(dif_max, 3)}).\n",
    "  Fusionadas: {nrow(contenidos)} de {nrow(fusionados)} se reconstruyen con {sum(contenidos$n)} eventos ",
    "(dif. maxima de magnitud: {signif(max(abs(contenidos$magnitud_api - contenidos$magnitud)), 3)}).\n",
    "  Eventos propios: {nrow(eventos_identificados)}."))
}
# ------------------------------------------------------------------------------

# -----------------------------------------------------------------------------#
# --- V. Conversion al formato de 01_copulas.R ----
# -----------------------------------------------------------------------------#

desde <- as.Date(config$periodo$desde)
hasta <- as.Date(config$periodo$hasta)

eventos <- eventos_identificados %>%
  dplyr::filter(fecha_inicio >= desde, fecha_inicio <= hasta) %>%
  dplyr::arrange(omm_id, dplyr::desc(tipo_evento), fecha_inicio) %>%
  dplyr::group_by(omm_id, tipo_evento) %>%
  dplyr::mutate(numero_evento = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    station_id          = omm_id,
    tipo_evento,
    conf_id             = conf_id,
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
                   "(identificados {nrow(eventos_identificados)}, fuera de periodo {nrow(eventos_identificados) - nrow(eventos)})"))
print(dplyr::count(eventos, tipo_evento))
message(glue::glue("Estaciones con eventos: {dplyr::n_distinct(eventos$station_id)} de {nrow(estaciones)}"))

if (!is.null(config$salida_estaciones)) {
  salida_estaciones <- file.path(repo_dir, config$salida_estaciones)
  estaciones %>%
    dplyr::select(omm_id, nombre, provincia = nivel_adm1, latitud, longitud, elevacion) %>%
    readr::write_csv(salida_estaciones)
  message(glue::glue("Estaciones guardadas en {salida_estaciones}"))
}
# ------------------------------------------------------------------------------
