#!/usr/bin/env bash
# TRIM 公共 shell 函数

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"

_to_tty() {
    { printf '%s\n' "$1" >&3; } 2>/dev/null || true
}

log() {
    local msg="[TRIM $(date '+%F %T')] $*"
    printf '%s\n' "$msg"
    _to_tty "$msg"
}

warn() {
    local msg="[TRIM $(date '+%F %T')] 警告: $*"
    printf '%s\n' "$msg" >&2
    _to_tty "$msg"
}

die() {
    local msg="[TRIM $(date '+%F %T')] 错误: $*"
    printf '%s\n' "$msg" >&2
    _to_tty "$msg"
    exit 1
}

trim_require_vars() {
    local name
    for name in "$@"; do
        if [[ -z "${!name:-}" ]]; then
            die "缺少环境变量 ${name}（请通过 pipeline.sh 运行，或自行 export 后重跑）"
        fi
    done
}

require_cmd() {
    command -v "$1" >/dev/null 2>&1 || die "找不到命令: $1"
}

require_file() {
    [[ -f "$1" ]] || die "找不到文件: $1"
}

# activate_env <conda 基目录> <环境名>
activate_env() {
    local conda_base="$1"
    local env_name="${2:-trim}"
    [[ -n "$conda_base" ]] || die "未设置 conda 安装目录（CONDA_BASE / --conda-base）"
    [[ -f "$conda_base/etc/profile.d/conda.sh" ]] || die "找不到 $conda_base/etc/profile.d/conda.sh"

    local restore_u=0
    case $- in
        *u*) restore_u=1; set +u ;;
    esac

    source "$conda_base/etc/profile.d/conda.sh"
    if ! conda activate "$env_name"; then
        [[ "$restore_u" == "1" ]] && set -u
        die "conda activate $env_name 失败"
    fi
    [[ "$restore_u" == "1" ]] && set -u
    return 0
}

need_work() {
    local path="$1"
    local label="${2:-$1}"
    if [[ -s "$path" && "${TRIM_FORCE:-0}" != "1" ]]; then
        log "已存在 $label，跳过（--force 可强制重跑）"
        return 1
    fi
    return 0
}
