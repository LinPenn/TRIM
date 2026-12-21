#!/usr/bin/env bash

set -euo pipefail
TRIM_BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TRIM_BASE_DIR
# shellcheck disable=SC1091
source "${TRIM_BASE_DIR}/utils.sh"
# shellcheck disable=SC1091
source "${TRIM_BASE_DIR}/config.sh"

usage() {
    cat <<'EOF'
用法: ./pipeline.sh -p <pdb> -r <受体链> -l <突变链> [-o <输出目录>] [选项]

必填:
  -p, --pdb <文件>     输入复合物 PDB 或 mmCIF（.cif 自动转成 PDB）
  -r, --rec <链>       受体链，多链用逗号分隔，如 A 或 A,C
  -l, --lig <链>       突变链，如 C

可选:
  -o, --out <目录>     输出目录，默认 out/<pdb名>_out
  -t, --thread <n>     并发数，默认取 config.sh 的 THREAD
      --top-k <n>      进入建模阶段的突变数，默认取 config.sh 的 MODEL_TOP_K（0=全部）
      --nstruct <n>    每个结构 relax 的构象数，默认取 config.sh 的 TMOL_NSTRUCT
      --batch <n>      每批 relax 的构象数，默认取 config.sh 的 TMOL_BATCH（0=一次全上）
      --pack <n>       一次 relax 里同时采样的突变体数，默认取 config.sh 的 TMOL_PACK（0=全部待跑）
      --device <n>     GPU 序号（预测与建模统一），默认取 config.sh 的 GPU
      --stage <名>     只跑某个阶段：design | predict | model | all（默认 all）
      --conda-base <d> conda 安装目录，覆盖 config.sh 的 CONDA_BASE
      --force          已有产物一律重算
      --dry-run        只打印将要执行的命令
      --list-chains    仅列出 PDB 的链与残基范围后退出
  -h, --help           显示本帮助
EOF
}

PDB=""; REC=""; LIG=""; OUTDIR=""; STAGE="all"; CONDAB=""
FORCE=0; DRY=0; LIST=0; TOPK=""; THREADS=""; NSTRUCT=""; BATCH=""; PACK=""

while (($#)); do
    case "$1" in
        -p|--pdb)        PDB="$2"; shift 2 ;;
        -r|--rec)        REC="$2"; shift 2 ;;
        -l|--lig)        LIG="$2"; shift 2 ;;
        -o|--out)        OUTDIR="$2"; shift 2 ;;
        -t|--thread)     THREADS="$2"; shift 2 ;;
        --top-k)         TOPK="$2"; shift 2 ;;
        --nstruct)       NSTRUCT="$2"; shift 2 ;;
        --batch)         BATCH="$2"; shift 2 ;;
        --pack)          PACK="$2"; shift 2 ;;
        --device)        GPU="$2"; shift 2 ;;
        --stage)         STAGE="$2"; shift 2 ;;
        --conda-base)    CONDAB="$2"; shift 2 ;;
        --force)         FORCE=1; shift ;;
        --dry-run)       DRY=1; shift ;;
        --list-chains)   LIST=1; shift ;;
        -h|--help)       usage; exit 0 ;;
        *)               die "未知参数: $1（--help 查看用法）" ;;
    esac
done

[[ -n "$PDB" ]] || { usage; die "缺少 -p <pdb>"; }
[[ -f "$PDB" ]] || [[ -f "${TRIM_BASE_DIR}/$PDB" ]] || die "找不到 PDB: $PDB"
[[ -f "$PDB" ]] || PDB="${TRIM_BASE_DIR}/$PDB"
PDB="$(cd "$(dirname "$PDB")" && pwd)/$(basename "$PDB")"

[[ -n "$CONDAB" ]] && CONDA_BASE="$CONDAB"
[[ -n "$THREADS" ]] && THREAD="$THREADS"
[[ -n "$TOPK" ]] && MODEL_TOP_K="$TOPK"
[[ -n "$NSTRUCT" ]] && TMOL_NSTRUCT="$NSTRUCT"
[[ -n "$BATCH" ]] && TMOL_BATCH="$BATCH"
[[ -n "$PACK" ]] && TMOL_PACK="$PACK"

TRIM_NAME="$(basename "$PDB")"
case "$TRIM_NAME" in
    *.pdb|*.PDB|*.cif|*.CIF|*.mmcif|*.MMCIF) TRIM_NAME="${TRIM_NAME%.*}" ;;
esac
TRIM_OUT="${OUTDIR:-${TRIM_BASE_DIR}/out/${TRIM_NAME}_out}"

# mmCIF 输入（含 AlphaFold3 输出）自动转成 PDB 再走流程
TRIM_PDB="$PDB"
case "$PDB" in
    *.cif|*.CIF|*.mmcif|*.MMCIF)
        CONV_PDB="${TRIM_OUT}/input_${TRIM_NAME}.pdb"
        CIF_PY="${CONDA_BASE}/envs/${CONDA_ENV}/bin/python"
        [[ -x "$CIF_PY" ]] || CIF_PY="python3"
        mkdir -p "$TRIM_OUT"
        "$CIF_PY" "${TRIM_BASE_DIR}/tools/sites.py" --cif-to-pdb "$PDB" --out "$CONV_PDB" \
            || die "cif 转 PDB 失败（需要 Biopython）: $PDB"
        TRIM_PDB="$CONV_PDB"
        ;;
esac
TRIM_REC_CHAINS="${REC//,/}"
TRIM_LIG_CHAINS="${LIG//,/}"
[[ -n "$REC" && -n "$LIG" ]] || [[ "$LIST" == "1" ]] || { usage; die "缺少 -r/-l（或先用 --list-chains 查看链名）"; }

STAGES="${TRIM_OUT}/.stages"
DESIGN_DIR="${TRIM_OUT}/design"
PREDICT_DIR="${TRIM_OUT}/predict"
TMOL_DIR="${TRIM_OUT}/tmol"
PLIP_DIR="${TRIM_OUT}/plip"
RESULT_DIR="${TRIM_OUT}/result"
STRUCT_DIR="${TRIM_OUT}/structure"

TRIM_FORCE="$FORCE"
TRIM_STAGE="$STAGE"
TRIM_THREAD="$THREAD"
TRIM_CONDA_BASE="$CONDA_BASE"
TRIM_CONDA_ENV="$CONDA_ENV"
TRIM_INTERFACE_RADIUS="$INTERFACE_RADIUS"
TRIM_BIND_PREDICTOR="$BIND_PREDICTOR"
TRIM_STAB_PREDICTOR="$STAB_PREDICTOR"
TRIM_ML_STAB_MAX="$ML_STAB_MAX"
TRIM_MODEL_TOP_K="$MODEL_TOP_K"
TRIM_PREDICT_DEVICE="$GPU"
TRIM_DEVICE="$GPU"
TRIM_PYTHIA_DIR="$PYTHIA_DIR"
TRIM_PYTHIA_MODEL="$PYTHIA_MODEL"
TRIM_SPURS_DIR="$SPURS_DIR"
TRIM_TMOL_ENV="$TMOL_ENV"
TRIM_TMOL_NSTRUCT="$TMOL_NSTRUCT"
TRIM_TMOL_BATCH="$TMOL_BATCH"
TRIM_TMOL_PACK="$TMOL_PACK"
TRIM_TMOL_MT_START="$TMOL_MT_START"
TRIM_TMOL_SEED="$TMOL_SEED"
TRIM_TMOL_DEVICE="$GPU"
TRIM_TMOL_NUM_REPEATS="$TMOL_NUM_REPEATS"
TRIM_PLIP_BIN="$PLIP_BIN"
TRIM_PLIP_JOBS="$PLIP_JOBS"
export TRIM_PDB TRIM_NAME TRIM_OUT TRIM_REC_CHAINS TRIM_LIG_CHAINS TRIM_FORCE TRIM_STAGE TRIM_THREAD \
       TRIM_CONDA_BASE TRIM_CONDA_ENV TRIM_INTERFACE_RADIUS TRIM_BIND_PREDICTOR TRIM_STAB_PREDICTOR \
       TRIM_ML_STAB_MAX TRIM_MODEL_TOP_K TRIM_TOPK TRIM_PREDICT_DEVICE TRIM_DEVICE \
       TRIM_PYTHIA_DIR TRIM_PYTHIA_MODEL TRIM_SPURS_DIR TRIM_TMOL_ENV TRIM_TMOL_NSTRUCT TRIM_TMOL_BATCH TRIM_TMOL_PACK TRIM_TMOL_MT_START TRIM_TMOL_SEED \
       TRIM_TMOL_DEVICE TRIM_TMOL_NUM_REPEATS TRIM_PLIP_BIN TRIM_PLIP_JOBS

# ---- 链名校验 ----
CHAIN_LIST="$(python3 "${TRIM_BASE_DIR}/tools/sites.py" --pdb "$TRIM_PDB" --list-chains)" \
    || die "读取链信息失败: $TRIM_PDB"

if [[ "$LIST" == "1" ]]; then
    printf '%s\n' "$CHAIN_LIST"
    exit 0
fi

chain_exists() {
    local want="$1" line
    while IFS= read -r line; do
        [[ -n "$line" ]] || continue
        [[ "${line%%$'\t'*}" == "$want" ]] && return 0
    done <<<"$CHAIN_LIST"
    return 1
}

IFS=',' read -ra _rec_arr <<<"$REC"
IFS=',' read -ra _lig_arr <<<"$LIG"
for c in "${_rec_arr[@]}" "${_lig_arr[@]}"; do chain_exists "$c" || die "PDB 里没有链 $c（可用: $(printf '%s ' "${_rec_arr[@]}" >/dev/null; printf '%s' "$CHAIN_LIST" | cut -f1 | tr '\n' ' ')）"; done
for c in "${_rec_arr[@]}"; do for d in "${_lig_arr[@]}"; do [[ "$c" == "$d" ]] && die "受体链与突变链不能重叠: $c"; done; done

mkdir -p "$STAGES" "$DESIGN_DIR" "$PREDICT_DIR/raw" "$TMOL_DIR/wt" "$TMOL_DIR/mt" "$PLIP_DIR" "$STRUCT_DIR" "$RESULT_DIR"
{
    printf '# TRIM 运行配置 %s\n' "$(date '+%F %T')"
    printf '%-22s %s\n' PDB "$TRIM_PDB" REC "$TRIM_REC_CHAINS" LIG "$TRIM_LIG_CHAINS" \
        INTERFACE_RADIUS "$TRIM_INTERFACE_RADIUS" BIND_PREDICTOR "$TRIM_BIND_PREDICTOR" \
        STAB_PREDICTOR "$TRIM_STAB_PREDICTOR" ML_STAB_MAX "$TRIM_ML_STAB_MAX" \
        MODEL_TOP_K "$TRIM_MODEL_TOP_K" TRIM_TOPK "$TRIM_TOPK" TMOL_NSTRUCT "$TRIM_TMOL_NSTRUCT" TMOL_BATCH "$TRIM_TMOL_BATCH" TMOL_PACK "$TRIM_TMOL_PACK" TMOL_MT_START "$TRIM_TMOL_MT_START" TMOL_SEED "$TRIM_TMOL_SEED" \
        TMOL_NUM_REPEATS "$TRIM_TMOL_NUM_REPEATS" PLIP_BIN "$TRIM_PLIP_BIN" THREAD "$TRIM_THREAD" 2>/dev/null \
        | tr -s ' ' | sed 's/^/  /'
} > "${TRIM_OUT}/run_config.txt"

log "PDB      $TRIM_PDB"
log "输出目录 $TRIM_OUT"
log "受体链   $TRIM_REC_CHAINS / 突变链 $TRIM_LIG_CHAINS / 界面半径 $TRIM_INTERFACE_RADIUS Å"

if [[ "$DRY" != "1" ]]; then
    activate_env "$TRIM_CONDA_BASE" "$TRIM_CONDA_ENV"
    TRIM_PYTHON="$(command -v python)"
    export TRIM_PYTHON
    log "python   $TRIM_PYTHON（conda $TRIM_CONDA_ENV）"
fi

want_stage() { [[ "$STAGE" == "all" || "$STAGE" == "$1" ]]; }
stage_done() { [[ -s "${STAGES}/$1.done" && "$FORCE" != "1" ]]; }

run_stage() {
    local name="$1"; shift
    want_stage "$name" || return 0
    if stage_done "$name"; then log "[stage] $name 已完成，跳过"; return 0; fi
    if [[ "$DRY" == "1" ]]; then log "[stage] $name 将执行: $*"; return 0; fi
    log "[stage] $name 开始"
    "$@" || die "阶段 $name 失败"
    date '+%F %T' > "${STAGES}/$name.done"
    log "[stage] $name 完成"
}

run_stage design  "${TRIM_PYTHON:-python3}" "${TRIM_BASE_DIR}/tools/sites.py" \
    --pdb "$TRIM_PDB" --rec "$TRIM_REC_CHAINS" --lig "$TRIM_LIG_CHAINS" \
    --radius "$TRIM_INTERFACE_RADIUS" --out "${DESIGN_DIR}/sites.csv"

run_stage predict bash "${TRIM_BASE_DIR}/script/predict.sh"

run_stage model   bash "${TRIM_BASE_DIR}/script/model.sh"

log "全部完成。结果目录: ${RESULT_DIR}"
