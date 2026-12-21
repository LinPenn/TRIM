#!/usr/bin/env bash
# TRIM 唯一配置点：所有可调参数都在这里

# ---------------------------------------------------------------- 位点
# 界面判据：突变链残基任一重原子与受体链任一重原子距离 <= 该值（Å）
INTERFACE_RADIUS=8.0

# ---------------------------------------------------------------- 预测
# 结合能预测器（tools/predictors.py 里登记的名字）：正值为结合减弱
BIND_PREDICTOR="pythia"
# 稳定性预测器：正值为去稳定
STAB_PREDICTOR="spurs"
# 稳定性过滤阈值：大于该值的突变被丢弃
ML_STAB_MAX=0.5
# 进入建模阶段的突变数（0 = 全部）
MODEL_TOP_K=50
# 重排图上展示的突变体数（0 = 全部；top-k 即按复合打分取前 k 个）
TRIM_TOPK=20
# GPU 序号
GPU="0"

# 模型位置（新增/更换模型时还要在 tools/predictors.py 的 PREDICTORS 登记环境名）
PYTHIA_DIR="$HOME/software/pythia_ppi"
PYTHIA_MODEL="ppi_affinity"
SPURS_DIR="$HOME/software/SPURS"

# ---------------------------------------------------------------- 建模
TMOL_ENV="tmol"
# 每个结构（WT 与每个突变体）独立 relax 的条数，取中位分构象作代表
TMOL_NSTRUCT=100
# 每个GPU同时采样的次数
TMOL_BATCH=100
# 一次 relax 里同时采样的突变体数（0=全部待跑突变体；显存不足时自动减半）
TMOL_PACK=400
TMOL_MT_START="crystal"
# 结构采样的种子
TMOL_SEED=2026
# fast_relax 的 pack/min 重复次数；WT 与突变体必须一致
TMOL_NUM_REPEATS=2

# ---------------------------------------------------------------- 互作
# 指向 plip 环境（请按本机实际路径修改）
PLIP_BIN="/path/to/conda/envs/plip/bin/plip"
PLIP_JOBS=16

# ---------------------------------------------------------------- 运行环境
# conda 安装目录（请按本机实际路径修改）
CONDA_BASE="$HOME/miniconda3"
# 跑 python 工具链的环境（numpy/pandas/matplotlib/seaborn/biopython）
CONDA_ENV="trim"
# 未指定 -t 时的并发数
THREAD=16
