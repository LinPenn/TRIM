#!/usr/bin/env bash
# predict 阶段
set -euo pipefail

TRIM_BASE_DIR="${TRIM_BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

source "${TRIM_BASE_DIR}/utils.sh"

trim_require_vars TRIM_PDB TRIM_OUT TRIM_REC_CHAINS TRIM_LIG_CHAINS TRIM_NAME TRIM_CONDA_BASE
PYTHON="${TRIM_PYTHON:-python}"
cd "$TRIM_BASE_DIR"

PREDICTOR_TIMEOUT=1800    # 单个适配器的超时上限（秒）
PRED="${TRIM_OUT}/predict"
RAW="${PRED}/raw"
SITES="${TRIM_OUT}/design/sites.csv"
mkdir -p "$RAW"
require_file "$SITES"
ADAPTER_OUT=""

run_adapter() {
    local role="$1" name="$2" spec kind env out meta
    spec="$("$PYTHON" tools/predictors.py spec "$name")" || die "未登记的预测器: $name"
    IFS=$'\t' read -r kind env <<<"$spec"

    case "$role" in
        binding)   [[ "$kind" == "binding"   || "$kind" == "both" ]] || die "$name 不是 binding 预测器（kind=$kind）" ;;
        stability) [[ "$kind" == "stability" || "$kind" == "both" ]] || die "$name 不是 stability 预测器（kind=$kind）" ;;
        *) die "未知角色 $role" ;;
    esac

    out="${RAW}/${role}.long.csv"
    meta="${RAW}/${role}.meta.json"
    if need_work "$out" "${role} 预测结果（$name）"; then
        local pargs=(tools/predictors.py "$name"
                     --pdb "$TRIM_PDB" --mutate-chain "$TRIM_LIG_CHAINS" --rec-chains "$TRIM_REC_CHAINS"
                     --sites "$SITES" --out "$out" --meta "$meta")
        local cmd
        if [[ "$env" != "-" ]]; then
            cmd=("${TRIM_CONDA_BASE}/bin/conda" run --no-capture-output -n "$env" python "${pargs[@]}")
        else
            cmd=("$PYTHON" "${pargs[@]}")
        fi
        log "[predict] ${role} <- ${name}（conda ${env}）开始"
        timeout "$PREDICTOR_TIMEOUT" "${cmd[@]}" \
            || die "${role} 预测失败（${name}，超时 ${PREDICTOR_TIMEOUT}s，见上方日志）"
        log "[predict] ${role} <- ${name} 完成"
    fi
    "$PYTHON" tools/predictors.py check --check "$out" --sites "$SITES" --label "$role" \
        || die "${role} 预测结果与位点表不一致"
    ADAPTER_OUT="$out"
}

log "[predict] 位点表 ${SITES}（$(($(wc -l < "$SITES") - 1)) 个位点）"
run_adapter binding "$TRIM_BIND_PREDICTOR"
BIND_FILE="$ADAPTER_OUT"
run_adapter stability "$TRIM_STAB_PREDICTOR"
STAB_FILE="$ADAPTER_OUT"
[[ -n "$BIND_FILE" && -n "$STAB_FILE" ]] || die "适配器没有产出结果路径"

log "[predict] 排序 + 稳定性过滤（<= $TRIM_ML_STAB_MAX）+ top$TRIM_MODEL_TOP_K"
"$PYTHON" tools/predictors.py combine \
    --sites "$SITES" --binding "$BIND_FILE" --stability "$STAB_FILE" \
    --stab-max "$TRIM_ML_STAB_MAX" --top-k "$TRIM_MODEL_TOP_K" \
    --out "${PRED}/selected_mutations.csv" \
    --queue "${PRED}/model_queue.csv" \
    --stats "${PRED}/predict_stats.json" \
    || die "排序/过滤失败"

log "[predict] 完成：${PRED}/selected_mutations.csv（全部通过），${PRED}/model_queue.csv（进入建模的 $TRIM_MODEL_TOP_K 个）"
