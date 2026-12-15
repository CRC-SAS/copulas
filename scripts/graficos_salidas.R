# -----------------------------------------------------------------------------#
# Rehace los graficos bivariados de periodo de retorno de UNA corrida de
# copulas a partir de copulas_<idc>.rds (no se reajusta nada), con los nombres
# reales de las estaciones, en dos variantes: sin y con colores ENSO.
#
# Uso (desde la raiz del repositorio; lo invoca scripts/graficos_salidas.sh):
#   Rscript scripts/graficos_salidas.R <config> <params> <archivos> [<nombres.csv>]
#   (los 3 primeros como en 01_copulas.R; nombres.csv con omm_id y nombre)
#
# Salidas en <DIR_SALIDA>/<idc>/ (DIR_SALIDA por defecto data/output/graficos):
#   pares_{sin,con}_enso/
#       los 3 pares del pipeline, en todas las estaciones con copula
#   duracion_intensidad_{sin,con}_enso/
#       un grafico duracion-intensidad por estacion:
#       - con la copula intensidad-duracion, si la estacion la tiene
#         (periodo_retorno_<id>_intensidad_duracion.png);
#       - si no, via la copula duracion-magnitud con I = M / D
#         (periodo_retorno_<id>_duracion_intensidad_via_magnitud.png).
#   duracion_intensidad_resumen.csv: metodo usado por estacion.
# -----------------------------------------------------------------------------#

rm(list = ls()); gc()
Sys.setenv(TZ = "UTC")
list.of.packages <- c("dplyr", "purrr", "tidyr", "lubridate", "magrittr", "yaml",
                      "ggplot2", "ggnewscale", "data.table", "tibble", "glue", "scales", "copula")
for (pack in list.of.packages) {
  if (!suppressPackageStartupMessages(require(pack, character.only = TRUE))) stop(paste0("Paquete no encontrado: ", pack))
}
rm(pack); gc()

normalize_dirnames <- function(dirnames) {
  if (is.atomic(dirnames)) dirnames <- base::sub('/$', '', dirnames)
  if (!is.atomic(dirnames))
    for (nm in names(dirnames)) dirnames[[nm]] <- normalize_dirnames(dirnames[[nm]])
  return(dirnames)
}
replace_run_identifier <- function(filenames, identifier) {
  if (is.atomic(filenames)) filenames <- base::sub('<\\*idc>', identifier, filenames)
  if (!is.atomic(filenames))
    for (nm in names(filenames)) filenames[[nm]] <- replace_run_identifier(filenames[[nm]], identifier)
  return(filenames)
}

args <- base::commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3, 4)) stop("Uso: graficos_salidas.R <config> <params> <archivos> [<nombres.csv>]")
config <- yaml::yaml.load_file(args[1])
config$dir <- normalize_dirnames(config$dir)
config$params <- yaml::yaml.load_file(args[2])
config$files <- yaml::yaml.load_file(args[3])
config$files <- replace_run_identifier(config$files, config$files$identificador_corrida)
archivo_nombres <- if (length(args) == 4 && nzchar(args[4])) args[4] else NA_character_
idc <- config$files$identificador_corrida
dir_salida <- glue::glue("{Sys.getenv('DIR_SALIDA', 'data/output/graficos')}/{idc}")
nsim <- as.integer(Sys.getenv("NSIM", "400000"))

source(glue::glue("{config$dir$lib}/Helpers.R"), echo = FALSE)
source(glue::glue("{config$dir$base}/lib/funciones_ajuste_distribuciones.R"), echo = FALSE)
source(glue::glue("{config$dir$base}/lib/funciones_enso.R"), echo = FALSE)
source(glue::glue("{config$dir$base}/lib/funciones_periodo_retorno.R"), echo = FALSE)
source(glue::glue("{config$dir$base}/lib/funciones_worker.R"), echo = FALSE)

# --- Eventos enriquecidos con ENSO (equivalente al PASO 4 de 01_copulas.R) ---
configuraciones_eventos <- purrr::pmap_dfr(
  .l = utils::tail(config$params$configuraciones.eventos, -1) %>% purrr::transpose(),
  .f = function(..., nombres_columnas) {
    tibble::tibble(..., .name_repair = "minimal") %>% setNames(nombres_columnas) },
  nombres_columnas = config$params$configuraciones.eventos[[1]]
)
eventos <- data.table::fread(glue::glue("{config$dir$data}/{config$files$eventos_identificados}")) %>%
  dplyr::filter(conf_id %in% configuraciones_eventos$conf_id) %>%
  dplyr::filter(realizacion <= config$params$n.realizaciones) %>%
  dplyr::filter(tipo_evento == config$params$eventos$tipo,
                duracion >= config$params$eventos$duracion_minima) %>%
  dplyr::as_tibble() %>%
  dplyr::mutate(fecha_inicio = as.Date(fecha_inicio), fecha_fin = as.Date(fecha_fin),
                referencia_comienzo = as.Date(referencia_comienzo), referencia_fin = as.Date(referencia_fin))
eventos_enso <- LeerEventosEnso(glue::glue("{config$dir$data}/{config$files$eventos_enso}"))
clasificacion_enso <- ClasificarMesesEnso(eventos_enso)
eventos <- eventos %>% dplyr::mutate(evento_enso = AsignarEventoEnso(fecha_inicio, clasificacion_enso))
if (!"categoria_episodio" %in% colnames(eventos)) eventos$categoria_episodio <- NA_character_
id_column <- IdentificarIdColumn(eventos)

eventos_completos <- eventos %>%
  dplyr::mutate(intensidad = abs(intensidad), magnitud = abs(magnitud),
                duracion = abs(duracion), minimo = abs(minimo), maximo = abs(maximo)) %>%
  dplyr::select(realizacion, !!id_column, tipo_evento, conf_id, numero_evento,
                fecha_inicio, evento_enso, categoria_episodio, intensidad, magnitud, duracion, minimo, maximo) %>%
  tidyr::pivot_longer(cols = c(intensidad, magnitud, duracion, minimo, maximo),
                      names_to = "variable", values_to = "valor") %>%
  dplyr::mutate(tipo_serie = "observada", n_serie = 0) %>%
  dplyr::arrange(variable)

# --- Ajuste multivariado ya calculado ---
resultado_filename <- glue::glue("{config$dir$data}/{config$files$copulas$resultado_final}")
if (!file.exists(resultado_filename)) stop(glue::glue("No existe {resultado_filename}"))
copulas_todas <- readRDS(resultado_filename) %>% dplyr::filter(tipo_serie == "observada")
copulas_finales_observada <- copulas_todas %>% dplyr::filter(!is.na(ajuste_multivariado))

# --- Nombres reales de las estaciones ---
if (!is.na(archivo_nombres)) {
  nombres <- data.table::fread(archivo_nombres, encoding = "UTF-8") %>%
    dplyr::transmute(id = as.character(omm_id), nombre_real = trimws(nombre))
  poner_nombres <- function(df) df %>%
    dplyr::mutate(id = as.character(!!rlang::sym(id_column))) %>%
    dplyr::left_join(nombres, by = "id") %>%
    dplyr::mutate(nombre = dplyr::coalesce(nombre_real, nombre)) %>%
    dplyr::select(-id, -nombre_real)
  copulas_todas <- poner_nombres(copulas_todas)
  copulas_finales_observada <- poner_nombres(copulas_finales_observada)
}

script_stub <- list(info = function(msg) invisible(NULL), warn = function(msg) cat("[WARN]", msg, "\n"))
niveles <- config$params$periodo_retorno$niveles_anios
continuidad <- !isFALSE(config$params$periodo_retorno$correccion_continuidad_duracion)
res_grilla <- config$params$periodo_retorno$resolucion_grilla
margen <- config$params$periodo_retorno$margen_grilla
variantes <- list(list(sufijo = "sin_enso", enso = FALSE), list(sufijo = "con_enso", enso = TRUE))
mkdir <- function(carpeta) { d <- glue::glue("{dir_salida}/{carpeta}"); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

# ---------------------------------------------------------------------------
# 1. Los 3 pares del pipeline
# ---------------------------------------------------------------------------
input <- copulas_finales_observada %>% dplyr::select(!!id_column, nombre, variable_x, variable_y)
pares <- list()
for (v in variantes) {
  d <- mkdir(glue::glue("pares_{v$sufijo}"))
  pares[[v$sufijo]] <- purrr::pmap_dfr(input, function(...) {
    CalcularPeriodoRetornoUC(
      input.value = tibble::tibble(...), script = script_stub,
      copulas.finales = copulas_finales_observada, eventos.completos = eventos_completos,
      niveles.anios = niveles, resolucion.grilla = res_grilla, margen.grilla = margen,
      dir.salida.png = d, colorear.enso = v$enso, correccion.continuidad.duracion = continuidad) %>%
      dplyr::select(!!id_column, variable_x, variable_y, archivo_png)
  })
  cat(glue::glue("[{idc}] pares_{v$sufijo}: {sum(!is.na(pares[[v$sufijo]]$archivo_png))}/{nrow(input)} graficos"), "\n")
}

# ---------------------------------------------------------------------------
# 2. Duracion-intensidad: copula I-D si existe, si no via copula D-M
# ---------------------------------------------------------------------------
# P(D > d, I > i) con I = M / D (magnitud = duracion * intensidad), por simulacion del Mvdc (x = duracion,
# y = magnitud). Misma simulacion que ProbabilidadConjuntaViaMagnitud(), pero evaluando toda la grilla de una
# vez: para cada d se ordena la intensidad simulada y se cuenta con findInterval.
GrillaViaMagnitud <- function(mvdc, N, n, grid_d, grid_i, desplazar_d, nsim, semilla = 20261023) {
  if (any(is.na(mvdc@copula@parameters))) stop("parameter is NA")
  set.seed(semilla)
  u <- copula::rCopula(nsim, mvdc@copula)
  D <- do.call(get(paste0("q", mvdc@margins[1])), c(list(u[, 1]), mvdc@paramMargins[[1]]))
  M <- do.call(get(paste0("q", mvdc@margins[2])), c(list(u[, 2]), mvdc@paramMargins[[2]]))
  ok <- is.finite(D) & is.finite(M) & D > 0
  I <- M[ok] / D[ok]; D <- D[ok]
  P <- vapply(grid_d, function(dd) {
    Is <- sort(I[D > dd - desplazar_d])
    (length(Is) - findInterval(grid_i, Is)) / nsim     # I > i  <=>  no (I <= i)
  }, numeric(length(grid_i)))                            # matriz length(grid_i) x length(grid_d)
  grilla <- tidyr::crossing(x = grid_d, y = grid_i)
  grilla$T <- N / (n * pmax(P[cbind(match(grilla$y, grid_i), match(grilla$x, grid_d))], 1e-6))
  grilla
}

es_par <- function(df, a, b) (df$variable_x == a & df$variable_y == b) | (df$variable_x == b & df$variable_y == a)
estaciones <- copulas_todas %>% dplyr::distinct(!!rlang::sym(id_column), nombre) %>%
  dplyr::rename(station = !!id_column) %>% dplyr::mutate(station = as.character(station)) %>% dplyr::arrange(station)
for (v in variantes) mkdir(glue::glue("duracion_intensidad_{v$sufijo}"))

resumen <- purrr::pmap_dfr(estaciones, function(station, nombre) {
  # a) copula intensidad-duracion del pipeline (se copia el grafico de pares_*)
  id_png <- purrr::map_chr(variantes, function(v) {
    p <- pares[[v$sufijo]] %>% dplyr::filter(as.character(!!rlang::sym(id_column)) == station,
                                              es_par(., "intensidad", "duracion"), !is.na(archivo_png))
    if (nrow(p) == 0) return(NA_character_)
    destino <- glue::glue("{dir_salida}/duracion_intensidad_{v$sufijo}/{basename(p$archivo_png[1])}")
    file.copy(p$archivo_png[1], destino, overwrite = TRUE)
    destino
  })
  if (all(!is.na(id_png))) {
    fam <- copulas_finales_observada %>%
      dplyr::filter(as.character(!!rlang::sym(id_column)) == station, es_par(., "intensidad", "duracion"))
    return(tibble::tibble(station_id = station, nombre = nombre, metodo = "copula_intensidad_duracion",
                          familia = sub("Copula$", "", class(fam$ajuste_multivariado[[1]]@copula)),
                          archivo_png = basename(id_png[1])))
  }

  # b) via copula duracion-magnitud
  dm <- copulas_finales_observada %>%
    dplyr::filter(as.character(!!rlang::sym(id_column)) == station,
                  variable_x == "duracion", variable_y == "magnitud",
                  vapply(ajuste_multivariado, isS4, logical(1)))
  if (nrow(dm) == 0)
    return(tibble::tibble(station_id = station, nombre = nombre, metodo = "sin_copula", familia = NA_character_, archivo_png = NA_character_))
  mv <- dm$ajuste_multivariado[[1]]
  ev <- eventos_completos %>% dplyr::filter(as.character(!!rlang::sym(id_column)) == station)
  evd <- ev %>% dplyr::filter(variable == "duracion"); evi <- ev %>% dplyr::filter(variable == "intensidad")
  stopifnot(identical(evd$numero_evento, evi$numero_evento))
  n <- nrow(evd); N <- as.numeric(diff(range(evd$fecha_inicio))) / 365.25
  d_obs <- evd$valor; i_obs <- evi$valor
  rx <- range(d_obs); ry <- range(i_obs)
  grid_d <- seq(rx[1], rx[2] + diff(rx) * margen, length.out = res_grilla)
  grid_i <- seq(ry[1], ry[2] + diff(ry) * margen, length.out = res_grilla)
  familia <- sub("Copula$", "", class(mv@copula))
  archivo <- glue::glue("periodo_retorno_{station}_duracion_intensidad_via_magnitud.png")
  ok <- tryCatch({
    grilla <- GrillaViaMagnitud(mv, N, n, grid_d, grid_i, ifelse(continuidad, 0.5, 0), nsim)
    titulo <- glue::glue("Período de retorno combinado vía duración-magnitud - cópula {Capitalizar(familia)}\n",
                         "{EtiquetaVariable('duracion')}-{EtiquetaVariable('intensidad')} ({nombre})")
    for (v in variantes)
      GraficarPeriodoRetorno(grilla, niveles, d_obs, i_obs, evd$evento_enso, nombre_x = "duracion", nombre_y = "intensidad",
                             titulo = titulo, archivo_png = glue::glue("{dir_salida}/duracion_intensidad_{v$sufijo}/{archivo}"),
                             categoria_obs = evd$categoria_episodio, colorear_enso = v$enso)
    TRUE
  }, error = function(e) { cat(glue::glue("[WARN] {idc} {station} via magnitud: {conditionMessage(e)}"), "\n"); FALSE })
  tibble::tibble(station_id = station, nombre = nombre,
                 metodo = if (ok) "via_duracion_magnitud" else "fallo_via_magnitud",
                 familia = familia, archivo_png = if (ok) as.character(archivo) else NA_character_)
})

readr::write_csv(resumen, glue::glue("{dir_salida}/duracion_intensidad_resumen.csv"))
cat(glue::glue("[{idc}] duracion-intensidad por estacion:"), "\n"); print(dplyr::count(resumen, metodo))
for (v in variantes)
  cat(glue::glue("[{idc}] duracion_intensidad_{v$sufijo}: {length(list.files(glue::glue('{dir_salida}/duracion_intensidad_{v$sufijo}')))} graficos"), "\n")
cat(glue::glue("[{idc}] Listo."), "\n")
