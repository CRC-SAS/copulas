#!/usr/bin/env bash
# Rehace los graficos bivariados de una corrida ya hecha con scripts/correr_copulas.sh
# (reusa data/output/copulas_<idc>.rds, no reajusta nada): los 3 pares y un
# grafico duracion-intensidad por estacion (copula I-D si existe, si no via la
# copula duracion-magnitud), sin y con colores ENSO. Ver scripts/graficos_salidas.R.
#
# Uso (desde cualquier lugar):
#   bash scripts/graficos_salidas.sh --eventos data/input/eventos_identificados_spi3.csv \
#        --parametros parametros_copulas_spi3.yml --tipo seco --idc spi3_seco \
#        [--nombres data/input/estaciones_spi3.csv] [--archivos data/configuracion_archivos_utilizados.yml] \
#        [--config configuracion_copulas.yml] [--zip]
#
#   --eventos, --parametros, --tipo, --idc, --archivos, --config: los mismos de la corrida
#   --nombres  CSV con omm_id y nombre de las estaciones (lo genera scripts/descarga_eventos.R)
#   --zip      arma <idc>_graficos_<AAAAMMDD>.zip en la raiz del repo
#
# Salida: data/output/graficos/<idc>/ (DIR_SALIDA cambia data/output/graficos).
# Log: run/graficos_<idc>.log

set -euo pipefail
cd "$(dirname "$0")/.."

EVENTOS="" PARAMETROS="" TIPO="" IDC="" NOMBRES=""
ARCHIVOS="data/configuracion_archivos_utilizados.yml"
CONFIG="configuracion_copulas.yml"
ZIP=FALSE

uso() { sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//' >&2; exit 1; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --eventos)    EVENTOS="$2"; shift 2 ;;
    --parametros) PARAMETROS="$2"; shift 2 ;;
    --tipo)       TIPO="$2"; shift 2 ;;
    --idc)        IDC="$2"; shift 2 ;;
    --nombres)    NOMBRES="$2"; shift 2 ;;
    --archivos)   ARCHIVOS="$2"; shift 2 ;;
    --config)     CONFIG="$2"; shift 2 ;;
    --zip)        ZIP=TRUE; shift ;;
    -h|--help)    uso ;;
    *) echo "Opcion desconocida: $1" >&2; uso ;;
  esac
done
[[ -n "$EVENTOS" && -n "$PARAMETROS" && -n "$TIPO" && -n "$IDC" ]] || uso
for f in "$EVENTOS" "$PARAMETROS" "$ARCHIVOS" "$CONFIG" ${NOMBRES:+"$NOMBRES"}; do
  [[ -f "$f" ]] || { echo "No existe: $f" >&2; exit 1; }
done

TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT
PARAMS_TMP="$TMP_DIR/parametros_${IDC}.yml"
ARCHIVOS_TMP="$TMP_DIR/archivos_${IDC}.yml"
Rscript scripts/preparar_corrida_copulas.R "$EVENTOS" "$PARAMETROS" "$ARCHIVOS" \
  "$TIPO" "$IDC" "" "$PARAMS_TMP" "$ARCHIVOS_TMP" "$NOMBRES"

DIR_SALIDA="${DIR_SALIDA:-data/output/graficos}"
export DIR_SALIDA
rm -rf "${DIR_SALIDA:?}/${IDC}"
LOG_FILE="run/graficos_${IDC}.log"
echo "=== $(date '+%F %T') graficos $IDC, log en $LOG_FILE ==="
if ! Rscript scripts/graficos_salidas.R "$CONFIG" "$PARAMS_TMP" "$ARCHIVOS_TMP" "$NOMBRES" > "$LOG_FILE" 2>&1; then
  echo "--- $IDC: FALLO, ver $LOG_FILE ---" >&2
  exit 1
fi

if [[ "$ZIP" == "TRUE" ]]; then
  ZIP_FILE="$PWD/${IDC}_graficos_$(date +%Y%m%d).zip"
  rm -f "$ZIP_FILE"
  (cd "$DIR_SALIDA" && zip -qr "$ZIP_FILE" "$IDC")
  echo "Zip: $(basename "$ZIP_FILE") ($(du -h "$ZIP_FILE" | cut -f1))"
fi
echo "--- $IDC: OK ($(date '+%F %T')) ---"
