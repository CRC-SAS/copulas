#!/usr/bin/env bash
# Corre 01_copulas.R para UN tipo de evento de un CSV de eventos cualquiera,
# junta los PNG de la corrida en data/output/png_<idc>/ y opcionalmente arma
# un zip con los RDS y los PNG.
#
# Uso (desde cualquier lugar):
#   bash scripts/correr_copulas.sh --eventos data/input/eventos_identificados_spi3.csv \
#        --parametros parametros_copulas_spi3.yml --tipo seco --idc spi3_seco \
#        [--estaciones 87544,87548] [--archivos data/configuracion_archivos_utilizados.yml] \
#        [--config configuracion_copulas.yml] [--nombres data/input/estaciones_spi3.csv]
#        [--zip] [--reusar]
#
#   --eventos     CSV de eventos (ruta relativa a la raiz del repo, dentro de data/)
#   --parametros  YAML de parametros base (ubicaciones y eventos.tipo se reemplazan)
#   --tipo        valor de tipo_evento a procesar
#   --idc         identificador de corrida (sufijo de los RDS y carpeta png_<idc>)
#   --estaciones  lista de estaciones separadas por coma. Sin esta opcion se usan
#                 todas las que tienen al menos min_cantidad_valores_ajuste_univariado
#                 eventos del tipo indicado.
#   --archivos    YAML de archivos base (default data/configuracion_archivos_utilizados.yml);
#                 se reemplazan eventos_identificados e identificador_corrida
#   --config      YAML de directorios y procesos (default configuracion_copulas.yml)
#   --nombres     CSV con omm_id y nombre de las estaciones (lo genera
#                 scripts/descarga_eventos.R); sin esta opcion: "Estacion <id>"
#   --zip         arma <idc>_resultados_<AAAAMMDD>.zip en la raiz del repo
#   --reusar      reusar.resultados: true (retoma desde los RDS guardados)
#
# Log de la corrida: run/copulas_<idc>.log

set -euo pipefail
cd "$(dirname "$0")/.."

EVENTOS="" PARAMETROS="" TIPO="" IDC="" ESTACIONES=""
ARCHIVOS="data/configuracion_archivos_utilizados.yml"
CONFIG="configuracion_copulas.yml"
NOMBRES=""
ZIP=FALSE REUSAR=FALSE

uso() { sed -n '2,27p' "$0" | sed 's/^# \{0,1\}//' >&2; exit 1; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --eventos)    EVENTOS="$2"; shift 2 ;;
    --parametros) PARAMETROS="$2"; shift 2 ;;
    --tipo)       TIPO="$2"; shift 2 ;;
    --idc)        IDC="$2"; shift 2 ;;
    --estaciones) ESTACIONES="$2"; shift 2 ;;
    --archivos)   ARCHIVOS="$2"; shift 2 ;;
    --config)     CONFIG="$2"; shift 2 ;;
    --nombres)    NOMBRES="$2"; shift 2 ;;
    --zip)        ZIP=TRUE; shift ;;
    --reusar)     REUSAR=TRUE; shift ;;
    -h|--help)    uso ;;
    *) echo "Opcion desconocida: $1" >&2; uso ;;
  esac
done
[[ -n "$EVENTOS" && -n "$PARAMETROS" && -n "$TIPO" && -n "$IDC" ]] || uso
for f in "$EVENTOS" "$PARAMETROS" "$ARCHIVOS" "$CONFIG"; do
  [[ -f "$f" ]] || { echo "No existe: $f" >&2; exit 1; }
done

TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT
PARAMS_TMP="$TMP_DIR/parametros_${IDC}.yml"
ARCHIVOS_TMP="$TMP_DIR/archivos_${IDC}.yml"

echo "=== $(date '+%F %T') tipo_evento=$TIPO idc=$IDC ==="
Rscript scripts/preparar_corrida_copulas.R "$EVENTOS" "$PARAMETROS" "$ARCHIVOS" \
  "$TIPO" "$IDC" "$ESTACIONES" "$PARAMS_TMP" "$ARCHIVOS_TMP" "$NOMBRES"
if [[ "$REUSAR" == "TRUE" ]]; then
  sed -i 's/^reusar.resultados:.*/reusar.resultados: true/' "$PARAMS_TMP"
fi

# Marca de tiempo: los PNG de esta corrida son los mas nuevos que este archivo
STAMP="$TMP_DIR/inicio"
touch "$STAMP"
rm -f run/CalcCopulas.pid

LOG_FILE="run/copulas_${IDC}.log"
if Rscript 01_copulas.R "$CONFIG" "$PARAMS_TMP" "$ARCHIVOS_TMP" > "$LOG_FILE" 2>&1; then
  ESTADO=OK
else
  ESTADO=FALLO
fi

# Los nombres de los PNG no incluyen el idc: moverlos a una carpeta propia
# para que la proxima corrida no los pise.
PNG_DIR="data/output/png_${IDC}"
mkdir -p "$PNG_DIR"
find data/output -maxdepth 1 -newer "$STAMP" \
  \( -name "periodo_retorno_*.png" -o -name "distribucion_univariada_*.png" \) \
  -exec mv {} "$PNG_DIR/" \;

if [[ "$ESTADO" != "OK" ]]; then
  echo "--- $TIPO ($IDC): FALLO, ver $LOG_FILE ---" >&2
  exit 1
fi

# Borrar PNG huerfanos (sin entrada en los RDS de periodo de retorno)
Rscript -e '
idc <- commandArgs(TRUE)[1]; dir <- file.path("data/output", paste0("png_", idc))
leer <- function(f) if (file.exists(f)) readRDS(f) else NULL
bi <- leer(file.path("data/output", paste0("periodo_retorno_", idc, ".rds")))
uv <- leer(file.path("data/output", paste0("periodo_retorno_univariado_", idc, ".rds")))
validos <- basename(stats::na.omit(c(bi$archivo_png, uv$archivo_png, uv$archivo_png_distribucion)))
huerfanos <- setdiff(list.files(dir, pattern = "\\.png$"), validos)
invisible(file.remove(file.path(dir, huerfanos)))
cat("PNG validos:", length(intersect(list.files(dir), validos)), "- huerfanos borrados:", length(huerfanos), "\n")
' "$IDC"

if [[ "$ZIP" == "TRUE" ]]; then
  ZIP_FILE="${IDC}_resultados_$(date +%Y%m%d).zip"
  rm -f "$ZIP_FILE"
  (cd data/output && zip -qr "../../$ZIP_FILE" ./*_"${IDC}".rds "png_${IDC}")
  echo "Zip: $ZIP_FILE ($(du -h "$ZIP_FILE" | cut -f1))"
fi

echo "--- $TIPO ($IDC): OK ($(date '+%F %T')), log en $LOG_FILE ---"
