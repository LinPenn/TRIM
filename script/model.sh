#!/usr/bin/env bash
# model 阶段
set -euo pipefail

TRIM_BASE_DIR="${TRIM_BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

source "${TRIM_BASE_DIR}/utils.sh"

trim_require_vars TRIM_PDB TRIM_OUT TRIM_REC_CHAINS TRIM_LIG_CHAINS TRIM_NAME TRIM_CONDA_BASE
PYTHON="${TRIM_PYTHON:-python}"
cd "$TRIM_BASE_DIR"

QUEUE="${TRIM_OUT}/predict/model_queue.csv"
TMOL_DIR="${TRIM_OUT}/tmol"
PLIP_DIR="${TRIM_OUT}/plip"
RESULT_DIR="${TRIM_OUT}/result"
STRUCT_DIR="$TRIM_OUT/structure"
mkdir -p "$TMOL_DIR/wt" "$TMOL_DIR/mt" "$PLIP_DIR" "$STRUCT_DIR" "$RESULT_DIR"
require_file "$QUEUE"
require_file "$TRIM_PLIP_BIN"

TMOL_TIMEOUT=86400      # tmol 建模超时上限（秒）
STRUCT_BSA_MODELS=10    # 计算埋藏面积使用的系综构象数
DUMP_DIR="${TMOL_DIR}/ensemble"
DUMP_ARG=(--dump-dir "$DUMP_DIR")
mkdir -p "$DUMP_DIR"
FORCE_ARG=()
[[ "${TRIM_FORCE:-0}" == "1" ]] && FORCE_ARG=(--force)

# ---- 1) tmol 系综 ----
if need_work "${TMOL_DIR}/mt/_done.json" "tmol 系综"; then
    log "[model] tmol（conda $TRIM_TMOL_ENV）：WT + $(($(wc -l < "$QUEUE") - 1)) 个突变体 × $TRIM_TMOL_NSTRUCT 条 relax"
    timeout "$TMOL_TIMEOUT" "${TRIM_CONDA_BASE}/bin/conda" run --no-capture-output -n "$TRIM_TMOL_ENV" \
        python tools/tmol_model.py \
        --pdb "$TRIM_PDB" --queue "$QUEUE" --outdir "$TMOL_DIR" \
        --mutate-chain "$TRIM_LIG_CHAINS" --rec-chains "$TRIM_REC_CHAINS" \
        --nstruct "$TRIM_TMOL_NSTRUCT" --batch "$TRIM_TMOL_BATCH" --pack "${TRIM_TMOL_PACK:-4}" --mt-start "$TRIM_TMOL_MT_START" --seed "$TRIM_TMOL_SEED" \
        --device "$TRIM_TMOL_DEVICE" --num-repeats "$TRIM_TMOL_NUM_REPEATS" \
        "${DUMP_ARG[@]}" \
        "${FORCE_ARG[@]}" \
        || die "tmol 建模失败（退出码 $?，超时上限 ${TMOL_TIMEOUT}s，见上方日志）"
fi

# ---- 2) 界面漂移质检 ----
if need_work "${TMOL_DIR}/rmsd.tsv" "界面 RMSD 质检"; then
    RMSD_LIST="${TMOL_DIR}/rmsd_list.tsv"
    : > "$RMSD_LIST"
    printf 'WT\t%s\n' "${TMOL_DIR}/wt/rep.pdb" >> "$RMSD_LIST"
    for rep in "${TMOL_DIR}"/mt/*/rep.pdb; do
        [[ -f "$rep" ]] || continue
        printf '%s\t%s\n' "$(basename "$(dirname "$rep")")" "$rep" >> "$RMSD_LIST"
    done
    "$PYTHON" tools/model.py rmsd --reference "$TRIM_PDB" --list "$RMSD_LIST" \
        --receptor "$TRIM_REC_CHAINS" --ligand "$TRIM_LIG_CHAINS" --cutoff 10.0 \
        --out "${TMOL_DIR}/rmsd.tsv" || die "界面 RMSD 质检失败"
fi

# ---- 3) PLIP计算互作情况 ----
if need_work "${PLIP_DIR}/plip_delta.csv" "PLIP 互作变化"; then
    "$PYTHON" tools/model.py plip --pdb "$TRIM_PDB" --tmol-dir "$TMOL_DIR" \
        --rec-chains "$TRIM_REC_CHAINS" --lig-chains "$TRIM_LIG_CHAINS" \
        --plip "$TRIM_PLIP_BIN" --jobs "$TRIM_PLIP_JOBS" --outdir "$PLIP_DIR" \
        || die "PLIP 互作分析失败"
fi

# ---- 4) 系综结构分析 ----
if [[ ! -d "$TMOL_DIR/ensemble" ]]; then
    log "[model] 跳过结构分析（没有系综坐标）"
elif need_work "$STRUCT_DIR/summary.txt" "系综结构分析"; then
    "$PYTHON" tools/model.py contacts --ensemble "$TMOL_DIR/ensemble" --pdb "$TRIM_PDB" \
        --queue "$QUEUE" --rec-chains "$TRIM_REC_CHAINS" --lig-chains "$TRIM_LIG_CHAINS" \
        --bsa-models "$STRUCT_BSA_MODELS" --outdir "$STRUCT_DIR" || die "系综结构分析失败"
fi

# ---- 5) 汇总与作图 ----
if need_work "${RESULT_DIR}/interaction_summary.csv" "结果汇总"; then
    "$PYTHON" tools/model.py summary --trim-out "$TRIM_OUT" --outdir "$RESULT_DIR" || die "汇总失败"
fi
# ---- 5b) 融合打分 ----
if [[ -f "${PLIP_DIR}/plip_delta.csv" && ( -d "${TRIM_OUT}/plip_medoid/pdb" || -f "${TMOL_DIR}/wt/rep.pdb" ) ]]; then
    if need_work "${RESULT_DIR}/fusion_scores.csv" "融合打分"; then
        "$PYTHON" tools/model.py fusion --system "$TRIM_NAME" --trim-out "$TRIM_OUT"             || die "融合打分失败"
    fi
fi
if need_work "${RESULT_DIR}/Rerank_Designs.pdf" "作图"; then
    "$PYTHON" tools/model.py plots --trim-out "$TRIM_OUT" --result-dir "$RESULT_DIR" \
        --lig-chains "$TRIM_LIG_CHAINS" --rec-chains "$TRIM_REC_CHAINS" --top-k "${TRIM_TOPK:-0}" || die "作图失败"
fi

log "[model] 完成：$RESULT_DIR"
