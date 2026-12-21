#!/usr/bin/env python3

import argparse
import csv
import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import matplotlib.lines as mlines
import matplotlib.patches as patches
import matplotlib.path as mpath
import numpy as np
import pandas as pd
import seaborn as sns

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
FIG_FONT = "Arial"
FIG_FONTSIZE = 13.0


def unify_text(fig, size=FIG_FONTSIZE, family=FIG_FONT):
    from matplotlib.text import Text
    fig.canvas.draw()
    for t in fig.findobj(Text):
        try:
            t.set_fontsize(size)
            t.set_fontfamily(family)
        except Exception:
            pass
    return fig


FIG_SCALE = 13.0 / 8.0


def save_figure(fig, path, dpi=600):
    w, h = fig.get_size_inches()
    fig.set_size_inches(w * FIG_SCALE, h * FIG_SCALE)
    unify_text(fig)
    base = os.path.splitext(str(path))[0]
    fig.savefig(base + ".pdf", format="pdf", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(base + ".png", dpi=dpi, bbox_inches="tight", pad_inches=0.02)
    return base + ".pdf", base + ".png"

# ----------------------------------------------------------------------
# common
# ----------------------------------------------------------------------
# TRIM 公共常量与纯函数


# --------------------------------------------------------------------------- 氨基酸
AA3_ORDER = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
]

AA1_ORDER = "ARNDCQEGHILKMFPSTWYV"

AA3_TO_AA1 = {aa3: AA1_ORDER[i] for i, aa3 in enumerate(AA3_ORDER)}

# 力场/PLIP 里常见的非标准写法，统一映射到标准残基
AA3_TO_AA1.update({
    "HIE": "H", "HID": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "CYX": "C", "CYM": "C", "MSE": "M", "ASH": "D", "GLH": "E", "LYN": "K",
})

AA1_TO_AA3 = {AA3_TO_AA1[aa3]: aa3 for aa3 in AA3_ORDER}

UNKNOWN_AA1 = "X"

# --------------------------------------------------------------------------- 相互作用

INTERACTIONS = {
    "hydrophobic_interactions": {"label": "Hydrophobic", "color": "#7F7F7F",
                                 "alpha": 0.5, "zorder": 1, "marker": "s"},
    "hydrogen_bonds": {"label": "Hydrogen Bonds", "color": "#1F77B4",
                       "alpha": 0.85, "zorder": 2, "marker": "o"},
    "pi_stacks": {"label": "Pi-Stacks", "color": "#9467BD",
                  "alpha": 0.85, "zorder": 3, "marker": "D"},
    "pi_cation_interactions": {"label": "Pi-Cation", "color": "#2CA02C",
                               "alpha": 0.85, "zorder": 4, "marker": "v"},
    "halogen_bonds": {"label": "Halogen Bonds", "color": "#BCBD22",
                      "alpha": 0.9, "zorder": 5, "marker": "P"},
    "salt_bridges": {"label": "Salt Bridges", "color": "#D62728",
                     "alpha": 0.9, "zorder": 6, "marker": "^"},
    "metal_complexes": {"label": "Metal Complexes", "color": "#17BECF",
                        "alpha": 0.9, "zorder": 7, "marker": "*"},
}

SUMMARY_INTERACTION_ORDER = (
    "hydrogen_bonds",
    "hydrophobic_interactions",
    "salt_bridges",
    "pi_stacks",
    "pi_cation_interactions",
    "halogen_bonds",
    "metal_complexes",
)

# --------------------------------------------------------------------------- 残基标签
# --------------------------------------------------------------------------- 质量控制
# 20 个 relax 构象的 dG 标准差超过它，说明系综没收敛，中位数代表性弱
NOISY_SD_THRESHOLD = 1.5
# |ΔΔG| 低于它与采样噪声不可分
LOW_DDG_THRESHOLD = 0.3
# relax 后界面 CA RMSD 超过它，说明界面被明显重排
REARRANGED_THRESHOLD = 1.0

MUTATION_RE = re.compile(r"^([A-Za-z])(\d+)([A-Za-z])$")
_RESNUM_RE = re.compile(r"\d+")


def parse_residue_label(label):

    s = str(label).strip()
    if not s:
        return None, None, None

    m = re.match(r"^([A-Za-z])([A-Za-z])(\d+)$", s)
    if m:
        return m.group(2).upper(), int(m.group(3)), m.group(1).upper()

    m = re.match(r"^([A-Za-z]{3})([A-Za-z])(\d+)$", s)
    if m:
        return m.group(2).upper(), int(m.group(3)), AA3_TO_AA1.get(m.group(1).upper(), UNKNOWN_AA1)

    m = re.search(r"([A-Za-z])\s*[:_\-]?\s*(\d+)", s)
    if m:
        chain, resnum = m.group(1).upper(), int(m.group(2))
        for code in re.findall(r"[A-Za-z]{3}", s):
            if code.upper() in AA3_TO_AA1:
                return chain, resnum, AA3_TO_AA1[code.upper()]
        return chain, resnum, UNKNOWN_AA1

    return None, None, None


def residue_number(label):
    m = _RESNUM_RE.search(str(label))
    return int(m.group()) if m else None


# --------------------------------------------------------------------------- 日志

def log(msg):
    print("[TRIM] {}".format(msg), file=sys.stderr)


def warn(msg):
    print("[TRIM][警告] {}".format(msg), file=sys.stderr)


def die(msg):
    print("[TRIM][错误] {}".format(msg), file=sys.stderr)
    sys.exit(1)


# --------------------------------------------------------------------------- 突变体命名

def convert_mutation_name(raw_mut, wt_map):

    m = MUTATION_RE.match(str(raw_mut).strip())
    if not m:
        return raw_mut
    _chain, pos_str, mut_aa = m.groups()
    wt_aa = (wt_map or {}).get(int(pos_str))
    if not wt_aa:
        return raw_mut
    return "{}{}{}".format(wt_aa, pos_str, mut_aa.upper())


def classify_description(description, wt_name):

    d = (description or "").strip()
    if not d:
        return None, None
    if d == wt_name:
        return "wt", None
    for token in d.split("_"):
        if MUTATION_RE.match(token):
            return "mut", token
    return None, None


def mutation_key(description, wt_name, wt_map=None):

    kind, tag = classify_description(description, wt_name)
    if kind == "wt":
        return wt_name
    if kind == "mut":
        return convert_mutation_name(tag, wt_map)
    return None


# --------------------------------------------------------------------------- 文件选择

def select_input_file(directory, keyword, exact_name=None):

    if exact_name:
        path = os.path.join(directory, exact_name)
        if os.path.isfile(path):
            return path
        warn("未找到 {!r}，退回按关键字匹配".format(path))

    files = sorted(glob.glob(os.path.join(directory, "*{}*.csv".format(keyword))))
    if not files:
        die("目录 '{}' 下没有文件名包含 '{}' 的 CSV".format(directory, keyword))
    if len(files) > 1:
        warn("目录 '{}' 下有 {} 个文件包含 '{}'，使用 {}".format(
            directory, len(files), keyword, os.path.basename(files[0])))
    return files[0]


# --------------------------------------------------------------------------- PLIP

def export_chain_residues(labels, chains, out_path):

    want = set(str(chains).upper())
    found = set()
    for label in labels:
        chain, num, aa1 = parse_residue_label(label)
        if chain in want and num is not None and aa1:
            found.add((num, aa1))

    ordered = sorted(found)
    if not ordered:
        return 0

    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        for num, aa1 in ordered:
            f.write("{},{}\n".format(num, aa1))
    return len(ordered)


# --------------------------------------------------------------------------- Rosetta

def _as_float(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None



# ----------------------------------------------------------------------
# adapter
# ----------------------------------------------------------------------
# 把 TRIM 的输出整理成五张图所需的标准输入

TYPES = ("hydrophobic_interactions", "hydrogen_bonds", "water_bridges", "salt_bridges",
         "pi_stacks", "pi_cation_interactions", "halogen_bonds", "metal_complexes")


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def adapter_write_csv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def aa1_of(res3):
    return AA3_TO_AA1.get(str(res3).strip().upper(), "X")


def res_label(res3, chain, resnr):
    return "{}{}{}".format(aa1_of(res3), str(chain).strip(), int(float(resnr)))


def adapter_main(argv=None):
    ap = argparse.ArgumentParser(description="整理五张图的输入")
    ap.add_argument("--trim-out", required=True, help="out/<名>_out")
    ap.add_argument("--name", default=None, help="体系名（缺省取目录名去掉 _out）")
    ap.add_argument("--outdir", default=None, help="输出目录（缺省 <trim-out>/figdata）")
    args = ap.parse_args(argv)

    trim = os.path.abspath(args.trim_out)
    name = args.name or os.path.basename(trim.rstrip("/")).replace("_out", "")
    outdir = os.path.abspath(args.outdir or os.path.join(trim, "figdata"))
    os.makedirs(outdir, exist_ok=True)

    sel = read_csv(os.path.join(trim, "predict", "selected_mutations.csv"))
    queue = read_csv(os.path.join(trim, "predict", "model_queue.csv"))
    counts = read_csv(os.path.join(trim, "plip", "counts.csv"))

    # ---- 1) 宽表：Position x 氨基酸（binding / stability）----
    # 优先用 predict/raw/*.long.csv：那是全部预测过的突变（每点 19 个替换）

    raw_b = os.path.join(trim, "predict", "raw", "binding.long.csv")
    raw_s = os.path.join(trim, "predict", "raw", "stability.long.csv")
    bind = {}
    stab = {}
    wt_map = {}
    if os.path.exists(raw_b) and os.path.exists(raw_s):
        long_b = read_csv(raw_b)
        long_s = read_csv(raw_s)
        s_by_key = {(int(float(r["resi"])), str(r["mut"]).strip().upper()): float(r["ddg"])
                    for r in long_s}
        n = 0
        for r in long_b:
            p = int(float(r["resi"]))
            mut = str(r["mut"]).strip().upper()
            if (p, mut) not in s_by_key:
                continue
            aa3 = AA1_TO_AA3.get(mut, mut)
            bind.setdefault(p, {})[aa3] = float(r["ddg"])
            stab.setdefault(p, {})[aa3] = s_by_key[(p, mut)]
            w = str(r["wt"]).strip().upper()
            if w and p not in wt_map:
                wt_map[p] = w
            n += 1

        worst = 0.0
        for r in sel:
            p = int(r["resi"])
            aa3 = AA1_TO_AA3.get(str(r["mut"]).strip().upper(), str(r["mut"]).strip().upper())
            if p in bind and aa3 in bind[p]:
                worst = max(worst, abs(bind[p][aa3] - float(r["binding_ddg"])),
                            abs(stab[p][aa3] - float(r["stability_ddg"])))
        if worst > 1e-3:
            raise SystemExit("raw long 与 selected_mutations 的 ddG 不一致（最大差 %.4f）" % worst)
        pos = sorted(bind)
        print("宽表来源：predict/raw/*.long.csv，%d 个位点、%d 个突变" % (len(pos), n))
    else:
        pos = sorted({int(r["resi"]) for r in sel})
        for r in sel:
            p = int(r["resi"])
            aa3 = AA1_TO_AA3.get(str(r["mut"]).strip().upper(), str(r["mut"]).strip().upper())
            bind.setdefault(p, {})[aa3] = float(r["binding_ddg"])
            stab.setdefault(p, {})[aa3] = float(r["stability_ddg"])
            w = str(r["wt"]).strip().upper()
            if w and p not in wt_map:
                wt_map[p] = w
        print("宽表来源：selected_mutations.csv（仅通过稳定性过滤的突变），%d 个位点" % len(pos))
    aas = list(AA3_ORDER)

    for fname, table in (("binding_wide.csv", bind), ("stability_wide.csv", stab)):
        rows = []
        for p in pos:
            rows.append([p] + [("{:.4f}".format(table[p][a]) if a in table[p] else "")
                               for a in aas])
        adapter_write_csv(os.path.join(outdir, fname), ["Position"] + aas, rows)
    adapter_write_csv(os.path.join(outdir, "wt_map.csv"), ["resi", "wt"],
              [[p, wt_map[p]] for p in sorted(wt_map)])

    # ---- 2) WT 互作 ----
    inter = read_csv(os.path.join(trim, "plip", "interactions.csv"))
    wt_rows = [r for r in inter if str(r.get("structure")).strip() == "WT"]
    if not wt_rows:
        raise SystemExit("plip/interactions.csv 里没有 WT 行")
    by_type = {}
    for r in wt_rows:
        itype = r["itype"].strip()
        by_type.setdefault(itype, []).append([
            res_label(r["restype"], r["reschain"], r["resnr"]),
            res_label(r["restype_lig"], r["reschain_lig"], r["resnr_lig"]),
            r.get("dist", ""),
        ])
    for itype, rows in by_type.items():
        adapter_write_csv(os.path.join(outdir, "PLIP_{}_{}.csv".format(name, itype)),
                  ["rec", "lig", "distance"], rows)

    # ---- 3) evaluate_plot / rerank_plot  ----
    q = {r["name"]: r for r in queue}
    counts_by = {r["structure"].strip(): r for r in counts}
    if "WT" not in counts_by:
        raise SystemExit("plip/counts.csv 里没有 WT 行")
    header = ["mutation", "delta_dG_separated"] + list(TYPES)
    rows = [[name, "0"] + [counts_by["WT"].get(t, 0) for t in TYPES]]
    modeled = [n for n in counts_by if n != "WT"]
    for n in modeled:
        r = q.get(n)
        if r is None:
            continue
        rows.append([n, r["binding_ddg"]] + [counts_by[n].get(t, 0) for t in TYPES])
    adapter_write_csv(os.path.join(outdir, "interaction_summary_fig.csv"), header, rows)

    print("figdata -> {}".format(outdir))
    print("  宽表位点 {}（{} .. {}）、突变体 {}".format(len(pos), pos[0], pos[-1], len(sel)))
    print("  WT 互作行 {}、类型 {}、摘要突变体 {}".format(
        len(wt_rows), len(by_type), len(rows) - 1))

# ----------------------------------------------------------------------
# bubble
# ----------------------------------------------------------------------
# 绘制 ΔΔG 气泡热图：颜色=ΔΔG_binding，大小=ΔΔG_stability

BUBBLE_ROW_IN = 0.22          
FIG_W_IN = 11.5
MARGIN_L_IN = 0.95
MARGIN_R_IN = 3.15     
MARGIN_B_IN = 1.15
MARGIN_T_IN = 0.85
BUBBLE_FILL = 0.68     
AXES_FACE = "white"    
STRIPE_COLOR = "#ededed" 
MARKER_EDGE = "#b6b6b6"  
MARKER_EDGE_LW = 0.35


def bubble_parse_args(argv=None):
    parser = argparse.ArgumentParser(description="绘制气泡热图 (Bubble Heatmap)")
    parser.add_argument("-d", "--directory", required=True, help="包含 binding / stability CSV 的目录")
    parser.add_argument("-o", "--output", default="Bubble_Heatmap.pdf", help="输出图片文件名")
    parser.add_argument("--binding-file", default=None, help="显式指定 binding CSV")
    parser.add_argument("--stability-file", default=None, help="显式指定 stability CSV")
    parser.add_argument("--color-limit", type=float, default=5.0, help="ΔΔG_binding 色标饱和值")
    parser.add_argument("--stability-limit", type=float, default=2.0,
                        help="ΔΔG_stability 气泡尺度饱和值（1GC1 实测 |ddG_stab| <= 2.0）")
    parser.add_argument("--size-min", type=float, default=10.0, help="最小气泡面积 pt^2")
    parser.add_argument("--size-max", type=float, default=None,
                        help="最大气泡面积 pt^2；缺省按行距自动取值，保证气泡不压到相邻行")
    parser.add_argument("--wt-file", default=None,
                        help="含 resi/wt 两列的表（缺省在 -d 目录里自动找）")
    parser.add_argument("--font", default="Arial", help="字体")
    return parser.parse_args(argv)


def bubble_size(values, limit, size_min, size_max):
    """把 ΔΔG_stability 映射成气泡面积并夹在 [size_min, size_max]，避免离群值画出巨泡。"""
    scaled = (np.clip(values, -limit, limit) + limit) / (2 * limit)
    return size_min + scaled * (size_max - size_min)


def load_wt_map(directory, explicit):
    """返回 {resi: wt_aa1}；找不到就返回空 dict（纵轴只写残基号）。"""
    candidates = [explicit] if explicit else []
    if not explicit:
        for name in sorted(os.listdir(directory)):
            low = name.lower()
            if low.endswith(".csv") and ("binding" in low or "interaction_summary" in low):
                candidates.append(os.path.join(directory, name))
    for path in candidates:
        if not path or not os.path.exists(path):
            continue
        try:
            df = pd.read_csv(path, usecols=lambda c: c.strip().lower() in ("resi", "position", "wt"))
        except Exception:
            continue
        cols = {c.strip().lower(): c for c in df.columns}
        resi_col = cols.get("resi") or cols.get("position")
        wt_col = cols.get("wt")
        if not resi_col or not wt_col:
            continue
        pairs = (df[[resi_col, wt_col]].dropna().astype(str)
                 .drop_duplicates(subset=[resi_col]))
        mapping = {}
        for resi, wt in pairs.values:
            resi_int = int(float(resi))
            aa1 = AA3_TO_AA1.get(wt.strip().capitalize(), wt.strip().upper())
            mapping[resi_int] = aa1 if aa1 in AA1_ORDER else UNKNOWN_AA1
        if mapping:
            print("残基号 -> WT 氨基酸：{}（来自 {}）".format(len(mapping), os.path.basename(path)))
            return mapping
    return {}


def place(fig_w_in, fig_h_in, x_in, y_in, w_in, h_in):
    """把英寸坐标换算成 figure 的分数坐标。"""
    return [x_in / fig_w_in, y_in / fig_h_in, w_in / fig_w_in, h_in / fig_h_in]


def bubble_main(argv=None):
    args = bubble_parse_args(argv)
    if not os.path.isdir(args.directory):
        die("目录不存在: {}".format(args.directory))

    binding_file = select_input_file(args.directory, "binding", args.binding_file)
    stability_file = select_input_file(args.directory, "stability", args.stability_file)
    print("已识别 Binding 文件: {}".format(os.path.basename(binding_file)))
    print("已识别 Stability 文件: {}".format(os.path.basename(stability_file)))

    output_path = args.output
    if os.path.dirname(output_path) == "":
        output_path = os.path.join(args.directory, output_path)

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = [args.font, "Helvetica", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    df_binding = pd.read_csv(binding_file)
    df_stability = pd.read_csv(stability_file)
    for name, df in (("binding", df_binding), ("stability", df_stability)):
        if "Position" not in df.columns:
            die("{} 缺少 'Position' 列".format(name))
        df["Position"] = df["Position"].astype(int)

    df_merged = pd.merge(
        df_binding.melt(id_vars="Position", var_name="Amino_Acid", value_name="Binding_DDG"),
        df_stability.melt(id_vars="Position", var_name="Amino_Acid", value_name="Stability_DDG"),
        on=["Position", "Amino_Acid"],
    ).dropna(subset=["Binding_DDG", "Stability_DDG"])
    if df_merged.empty:
        die("两份 CSV 没有可对齐的 Position/氨基酸组合")

    present = set(df_merged["Amino_Acid"].unique())
    aa_order = [aa for aa in AA3_ORDER if aa in present]
    aa_order += sorted(present - set(aa_order))
    pos_order = sorted(df_merged["Position"].unique(), reverse=True)

    df_merged["X_Index"] = df_merged["Amino_Acid"].map({aa: i for i, aa in enumerate(aa_order)})
    df_merged["Y_Index"] = df_merged["Position"].map({p: i for i, p in enumerate(pos_order)})

    n_rows = len(pos_order)
    axes_h_in = max(3.2, BUBBLE_ROW_IN * n_rows)
    fig_h_in = axes_h_in + MARGIN_B_IN + MARGIN_T_IN
    axes_w_in = FIG_W_IN - MARGIN_L_IN - MARGIN_R_IN
    pitch_pt = axes_h_in * 72.0 / n_rows
    size_max = args.size_max if args.size_max else (np.pi / 4.0) * (BUBBLE_FILL * pitch_pt) ** 2
    if size_max <= args.size_min:
        size_max = args.size_min * 4.0
    print("行距 {:.1f} pt，气泡直径 {:.1f} pt -> 面积 {:.0f}..{:.0f} pt^2".format(
        pitch_pt, 2 * np.sqrt(size_max / np.pi), args.size_min, size_max))

    fig = plt.figure(figsize=(FIG_W_IN, fig_h_in))
    ax = fig.add_axes(place(FIG_W_IN, fig_h_in, MARGIN_L_IN, MARGIN_B_IN, axes_w_in, axes_h_in))

    ax.set_facecolor(AXES_FACE)
    if STRIPE_COLOR:
        for i in range(0, n_rows, 2):
            ax.axhspan(i - 0.5, i + 0.5, color=STRIPE_COLOR, lw=0, zorder=0)

    df_merged["Bubble_Size"] = bubble_size(
        df_merged["Stability_DDG"].astype(float).values,
        args.stability_limit, args.size_min, size_max)

    cmap = mcolors.LinearSegmentedColormap.from_list("binding_ddg", ["#3B4CC0", "white", "#B40426"])
    scatter = ax.scatter(
        df_merged["X_Index"], df_merged["Y_Index"], s=df_merged["Bubble_Size"],
        c=df_merged["Binding_DDG"], cmap=cmap, edgecolors=MARKER_EDGE,
        linewidths=MARKER_EDGE_LW, alpha=0.92,
        vmin=-args.color_limit, vmax=args.color_limit, zorder=2,
    )

    ax.set_xticks(range(len(aa_order)))
    ax.set_xticklabels([aa.capitalize() for aa in aa_order], fontsize=9, rotation=0)
    ax.set_yticks(range(len(pos_order)))
    aa_cols = [c for c in df_binding.columns if c != "Position"]
    wt_map = {}
    for pos in pos_order:
        present_aa = {aa for aa in aa_cols
                      if pd.notna(df_binding.loc[df_binding["Position"] == pos, aa]).any()}
        missing = [aa for aa in AA3_ORDER if aa not in present_aa]
        if len(missing) == 1:
            wt_map[int(pos)] = AA3_TO_AA1.get(missing[0], UNKNOWN_AA1)
    wt_map.update(load_wt_map(args.directory, args.wt_file))
    if wt_map:
        print("纵轴标注 {}/{} 个位点的 WT 氨基酸".format(len(wt_map), len(pos_order)))
    ylabels = ["{}{}".format(wt_map[p], p) if p in wt_map else str(p) for p in pos_order]
    ax.set_yticklabels(ylabels, fontsize=7.6 if n_rows > 45 else 9.0)
    ax.set_xlim(-0.6, len(aa_order) - 0.4)
    ax.set_ylim(-0.6, n_rows - 0.4)
    ax.tick_params(length=2)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)

    ax.set_title("Bubble heatmap of mutational effects", fontsize=13, pad=12)

    ax.set_xlabel("substituted residue", fontsize=10)

    cbar_h_in = min(4.0, axes_h_in * 0.45)
    cbar_y_in = MARGIN_B_IN + axes_h_in * 0.5 - cbar_h_in * 0.5
    cax = fig.add_axes(place(FIG_W_IN, fig_h_in, FIG_W_IN - MARGIN_R_IN + 0.40, cbar_y_in,
                             0.22, cbar_h_in))
    cbar = fig.colorbar(scatter, cax=cax)
    cbar.set_label("binding ddG (kcal/mol)", fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    legend_vals = np.array([-args.stability_limit, 0.0, args.stability_limit])
    legend_sizes = bubble_size(legend_vals, args.stability_limit, args.size_min, size_max)
    handles = [plt.scatter([], [], s=size, c="white", edgecolors="gray", label="{:.1f}".format(val))
               for val, size in zip(legend_vals, legend_sizes)]
    fig.legend(handles=handles, title="stability ddG (kcal/mol)",
               loc="upper left",
               bbox_to_anchor=(cax.get_position().x0, (cbar_y_in - 0.28) / fig_h_in),
               frameon=False, labelspacing=0.85, title_fontsize=8.5, fontsize=8,
               handletextpad=0.4, borderaxespad=0.0, borderpad=0.0)

    save_figure(fig, output_path)
    plt.close(fig)
    print("绘图完成！图片已保存为: {}".format(output_path))

# ----------------------------------------------------------------------
# evaluate
# ----------------------------------------------------------------------
# 根据 interaction_summary.csv 输出互作条数变化折线图

EVAL_ENERGY_COL = "delta_dG_separated"

def evaluate_parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="生成互作条数变化图。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-n", "--name", required=True, help="CSV 中代表 WT 的 mutation 值")
    p.add_argument("-i", "--input", required=True, help="interaction_summary.csv 路径")
    p.add_argument("-o", "--outdir", required=True, help="输出目录")
    p.add_argument("--font", default="Arial", help="字体")
    return p.parse_args(argv)


def set_style(font_family):
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = [font_family, "Helvetica", "DejaVu Sans"]
    plt.rcParams["font.size"] = 8
    plt.rcParams["axes.linewidth"] = 1
    plt.rcParams["xtick.major.width"] = 1
    plt.rcParams["ytick.major.width"] = 1
    plt.rcParams["axes.labelsize"] = 8
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    sns.set_context("paper", rc={"lines.linewidth": 1.5})


def plot_interaction_delta(df, outdir, wt_name):
    wt_df = df[df["mutation"] == wt_name]
    if wt_df.empty:
        die("CSV 中没有 WT 行（mutation == {}）".format(wt_name))
    wt_row = wt_df.iloc[0]

    # 全为 0 的类别不进图
    dead = [key for key in SUMMARY_INTERACTION_ORDER
            if key in df.columns and float(df[key].astype(float).abs().sum()) == 0.0]
    if dead:
        print("提示：{} 在本次结果中全为 0，图中略过".format(", ".join(dead)))

    to_plot = [(spec["label"], key) for key in SUMMARY_INTERACTION_ORDER
               for spec in [INTERACTIONS[key]] if key in df.columns and key not in dead]
    if not to_plot:
        die("CSV 中没有任何互作条数列（hydrogen_bonds / salt_bridges ...）")

    if EVAL_ENERGY_COL not in df.columns:
        die("CSV 缺少列: {}".format(EVAL_ENERGY_COL))

    df_mut = df[df["mutation"] != wt_name].copy()
    if df_mut.empty:
        print("警告: 只有 WT，没有突变体，跳过互作图")
        return

    df_mut = df_mut.sort_values(EVAL_ENERGY_COL, ascending=False)
    mutants = df_mut["mutation"].astype(str).tolist()

    plt.figure(figsize=(12, 5))
    y_max = 0.0
    for key in SUMMARY_INTERACTION_ORDER:
        if key not in df.columns or key in dead:
            continue
        spec = INTERACTIONS[key]
        y = df_mut[key].astype(float).values
        wt_val = float(wt_row[key])
        y_max = max(y_max, float(np.nanmax(y)) if len(y) else 0.0, wt_val)

        plt.plot(mutants, y, label=spec["label"], color=spec["color"],
                 marker=spec["marker"], markersize=3, linewidth=1)
        plt.axhline(wt_val, color=spec["color"], linestyle="--", linewidth=1, alpha=0.5)
        plt.text(len(mutants) - 1, wt_val, " WT", color=spec["color"], fontsize=8, va="center")

    plt.xlabel("Mutants")
    plt.ylabel("Number of Interactions")
    plt.xticks(rotation=90, fontsize=8)
    plt.ylim(0, y_max + 2)
    plt.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.04), ncol=3)

    ax = plt.gca()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.gcf().suptitle("Change in protein\u2013protein interactions", fontsize=8, y=1.10)
    out = os.path.join(outdir, "Interaction_Analysis.pdf")
    plt.tight_layout()
    save_figure(plt.gcf(), out)
    plt.close()
    print("Saved: {}".format(out))


def evaluate_main(argv=None):
    args = evaluate_parse_args(argv)
    if not os.path.exists(args.input):
        die("找不到输入 CSV: {}".format(args.input))

    os.makedirs(args.outdir, exist_ok=True)
    set_style(args.font)

    df = pd.read_csv(args.input)
    if "mutation" not in df.columns:
        die("CSV 必须有 'mutation' 列")

    plot_interaction_delta(df, args.outdir, args.name)

# ----------------------------------------------------------------------
# interaction
# ----------------------------------------------------------------------
# 绘制受体-配体互作弦图（多互作类型），并可导出某条链的残基列表。

FIG_WIDTH = 7
FIG_HEIGHT = 10
X_REC = 0.2
X_LIG = 0.8
BAR_WIDTH = 0.015


def draw_sigmoid(ax, y1, y2, x1, x2, color, alpha, zorder, lw=1.5):
    verts = [(x1, y1), (x1 + (x2 - x1) / 2, y1), (x1 + (x2 - x1) / 2, y2), (x2, y2)]
    codes = [mpath.Path.MOVETO, mpath.Path.CURVE4, mpath.Path.CURVE4, mpath.Path.CURVE4]
    ax.add_patch(patches.PathPatch(
        mpath.Path(verts, codes), facecolor="none", edgecolor=color,
        lw=lw, alpha=alpha, capstyle="round", zorder=zorder))


def build_y_map(items):
    n = len(items)
    if n <= 1:
        return {items[0]: 0.5} if n == 1 else {}
    return {item: 0.05 + 0.90 * (i / (n - 1)) for i, item in enumerate(items)}


def interaction_parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="从 PLIP CSV 绘制受体-配体互作图，并可选导出指定链的残基。")
    p.add_argument("-p", "--prefix", required=True, help="PLIP CSV 文件名前缀")
    p.add_argument("-o", "--out", default="Multi_Interaction.pdf", help="输出")
    p.add_argument("--font", default="Arial", help="字体")
    p.add_argument("--dpi", type=int, default=600, help="PNG 的 DPI")
    p.add_argument("-e", "--export_chain", default=None,
                   help="要导出残基的链，可用 'A' 或 'AB'")
    p.add_argument("-eo", "--export_out", default=None,
                   help="导出文件路径（缺省 <prefix>_chain<链>_residues.txt）")
    return p.parse_args(argv)


def load_interactions(prefix):
    all_data = []
    for itype, spec in INTERACTIONS.items():
        fname = "{}_{}.csv".format(prefix, itype)
        if not os.path.exists(fname):
            print("  - {}: 缺少 {}，跳过".format(spec["label"], fname))
            continue
        try:
            df = pd.read_csv(fname)
        except Exception as exc:
            print("  - {}: 读取 {} 失败: {}".format(spec["label"], fname, exc))
            continue
        if "rec" not in df.columns or "lig" not in df.columns:
            print("  - {}: {} 缺少 rec/lig 列，跳过".format(spec["label"], fname))
            continue
        df = df[["rec", "lig"]].drop_duplicates()
        print("  - {}: {} 条互作".format(spec["label"], len(df)))
        for _, row in df.iterrows():
            all_data.append({"rec": row["rec"], "lig": row["lig"], "type": itype})
    return all_data


def interaction_main(argv=None):
    args = interaction_parse_args(argv)
    plt.rcParams["font.family"] = args.font

    print("读取 CSV ...")
    all_data = load_interactions(args.prefix)
    if not all_data:
        die("没有读到任何互作数据（前缀 {}）".format(args.prefix))

    if args.export_chain:
        out_path = args.export_out or "{}_chain{}_residues.txt".format(
            args.prefix, args.export_chain.upper())
        labels = [item["rec"] for item in all_data] + [item["lig"] for item in all_data]
        n = export_chain_residues(labels, args.export_chain, out_path)
        if n:
            print("[export] 写出链 {} 的 {} 个残基 -> {}".format(
                args.export_chain.upper(), n, out_path))
        else:
            print("[export] 链 {} 没有可导出的残基".format(args.export_chain.upper()))

    rec_sorted = sorted({d["rec"] for d in all_data}, key=lambda x: residue_number(x) or 0,
                        reverse=True)
    lig_sorted = sorted({d["lig"] for d in all_data}, key=lambda x: residue_number(x) or 0,
                        reverse=True)
    rec_y = build_y_map(rec_sorted)
    lig_y = build_y_map(lig_sorted)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))
    for item in sorted(all_data, key=lambda d: INTERACTIONS[d["type"]]["zorder"]):
        r, l, itype = item["rec"], item["lig"], item["type"]
        if r not in rec_y or l not in lig_y:
            continue
        spec = INTERACTIONS[itype]
        draw_sigmoid(ax, rec_y[r], lig_y[l], X_REC, X_LIG,
                     color=spec["color"], alpha=spec["alpha"], zorder=spec["zorder"], lw=1.5)

    for name, y in rec_y.items():
        ax.add_patch(patches.Rectangle((X_REC - BAR_WIDTH, y - 0.006), BAR_WIDTH, 0.012,
                                       facecolor="#555555", edgecolor="none", zorder=10))
        ax.text(X_REC - BAR_WIDTH - 0.02, y, str(name), ha="right", va="center", fontsize=10)
    for name, y in lig_y.items():
        ax.add_patch(patches.Rectangle((X_LIG, y - 0.006), BAR_WIDTH, 0.012,
                                       facecolor="#555555", edgecolor="none", zorder=10))
        ax.text(X_LIG + BAR_WIDTH + 0.02, y, str(name), ha="left", va="center", fontsize=10)

    ax.text(X_REC, 0.98, "Receptor", ha="center", va="bottom", fontsize=14)
    ax.text(X_LIG, 0.98, "Ligand", ha="center", va="bottom", fontsize=14)

    appeared = {d["type"] for d in all_data}
    handles = [
        mlines.Line2D([], [], color=spec["color"], lw=3, label=spec["label"])
        for itype, spec in sorted(INTERACTIONS.items(), key=lambda kv: kv[1]["zorder"])
        if itype in appeared
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.05),
              ncol=3, frameon=False, fontsize=11)

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    plt.tight_layout()

    out = args.out
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig = plt.gcf()
    fig.suptitle("Protein\u2013residue interaction network", fontsize=15, fontweight="normal", y=1.02)
    pdf_out, png_out = save_figure(fig, out)
    print("Done! Saved PDF: {} | PNG: {}".format(pdf_out, png_out))
    plt.close()

# ----------------------------------------------------------------------
# rerank
# ----------------------------------------------------------------------
# 按复合打分对设计突变重排名并出图

RERANK_ENERGY_COL = "delta_dG_separated"
RERANK_CHARGE = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
C_DDG = "#4c9f70"
C_CONTACTS = "#2a6fdb"
C_DCHG = "#e08b1e"
C5 = ("#2a6fdb", "#e08b1e", "#4c9f70", "#c0392b", "#8e7cc3")
RERANK_ROW_IN = 0.27
DEFAULT_TERMS = "z_py=ddG_Bind,z_iface=iface,z_sc=sc,z_site=interaction,z_cres=contact"

def rerank_parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="按复合打分对设计突变重排名并出图",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-n", "--name", required=True, help="CSV 中代表 WT 的 mutation 值")
    p.add_argument("-i", "--input", required=True, help="interaction_summary.csv 路径")
    p.add_argument("--hotspots", required=True,
                   help="wt_hotspots.csv（提供逐位点 n_contact_atoms）")
    p.add_argument("-o", "--outdir", required=True, help="输出目录")
    p.add_argument("--top-k", type=int, default=0, help="图上展示的突变体数（0 = 全部）")
    p.add_argument("--w-struct", type=float, default=2.0, help="结构项权重 w（仅内置公式）")
    p.add_argument("--score-csv", default="",
                   help="外部复合打分表（如 result/fusion_scores.csv）；给定时不再用内置公式")
    p.add_argument("--score-col", default="score", help="--score-csv 中的复合打分列")
    p.add_argument("--terms", default="",
                   help="各项贡献列与标签，形如 z_py=ddG_Bind,z_iface=iface；默认五项")
    p.add_argument("--font", default="Arial", help="字体")
    return p.parse_args(argv)


def parse_mutation(name):
    text = str(name).strip()
    if ":" in text:
        text = text.split(":", 1)[1]
    if len(text) < 3:
        return None
    try:
        resi = int(text[1:-1])
    except ValueError:
        return None
    return text[0].upper(), resi, text[-1].upper()


def zscore(values):
    arr = np.asarray(values, dtype=float)
    sd = float(arr.std())
    return (arr - arr.mean()) / sd if sd > 0 else np.zeros_like(arr)


def load_hotspots(path):
    df = pd.read_csv(path)
    for column in ("resi", "n_contact_atoms"):
        if column not in df.columns:
            die("{} 缺少列: {}".format(os.path.basename(path), column))
    return {int(r): float(n) for r, n in zip(df["resi"], df["n_contact_atoms"])}


def parse_terms(text):
    out = []
    for chunk in (text or DEFAULT_TERMS).split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        col, _, label = chunk.partition("=")
        out.append((col.strip(), (label.strip() or col.strip())))
    return out

def build_table(df, hotspots, wt_name, w_struct):
    rows = []
    missing = []
    for _, rec in df.iterrows():
        name = str(rec["mutation"])
        if name == wt_name:
            continue
        try:
            ddg = float(rec[RERANK_ENERGY_COL])
        except (KeyError, TypeError, ValueError):
            continue
        parsed = parse_mutation(name)
        if parsed is None:
            warn("无法解析突变名 {}，跳过".format(name))
            continue
        wt_aa, resi, mut_aa = parsed
        if resi in hotspots:
            ncon = hotspots[resi]
        else:
            ncon = 0.0
            missing.append(name)
        dchg = abs(RERANK_CHARGE.get(mut_aa, 0.0) - RERANK_CHARGE.get(wt_aa, 0.0))
        rows.append(dict(mutation=name, resi=resi, wt=wt_aa, mut=mut_aa, ddg=ddg,
                         n_contact_atoms=ncon, abs_dchg=round(dchg, 3)))
    if not rows:
        die("没有可用的突变体行（需要 mutation 与 {} 列）".format(RERANK_ENERGY_COL))
    if missing:
        warn("{} 个突变体的位点不在 hotspots 表内（接触密度按 0 计）：{}".format(
            len(missing), ", ".join(missing[:5])))
    table = pd.DataFrame(rows)
    table["z_ddg"] = zscore(table["ddg"])
    table["z_contacts"] = zscore(np.log1p(table["n_contact_atoms"]))
    table["z_dchg"] = zscore(table["abs_dchg"])
    table["composite"] = table["z_ddg"] + w_struct * (table["z_contacts"] + table["z_dchg"])
    table["rank_ddg"] = table["ddg"].rank(ascending=False, method="first").astype(int)
    table["rank_composite"] = table["composite"].rank(ascending=False, method="first").astype(int)
    return table.sort_values("composite", ascending=False).reset_index(drop=True)


def build_table_fusion(df, hotspots, wt_name, score_csv, score_col, terms):
    ext = pd.read_csv(score_csv)
    base = os.path.basename(score_csv)
    if "name" not in ext.columns:
        die("{} 缺少 'name' 列".format(base))
    if score_col not in ext.columns:
        die("{} 缺少列: {}".format(base, score_col))
    for col, _ in terms:
        if col not in ext.columns:
            die("{} 缺少列: {}（--terms 指定）".format(base, col))
    ddg_of = {}
    for _, rec in df.iterrows():
        name = str(rec["mutation"])
        if name == wt_name:
            continue
        try:
            ddg_of[name] = float(rec[RERANK_ENERGY_COL])
        except (KeyError, TypeError, ValueError):
            ddg_of[name] = float("nan")
    rows = []
    for _, rec in ext.iterrows():
        name = str(rec["name"])
        parsed = parse_mutation(name)
        if parsed is None:
            warn("无法解析突变名 {}，跳过".format(name))
            continue
        wt_aa, resi, mut_aa = parsed
        row = dict(mutation=name, resi=resi, wt=wt_aa, mut=mut_aa,
                   ddg=ddg_of.get(name, float("nan")),
                   n_contact_atoms=hotspots.get(resi, 0.0))
        total = 0.0
        for col, _ in terms:
            val = float(rec[col])
            row[col] = val
            total += val
        row["composite"] = float(rec[score_col])
        row["sum_terms"] = total
        rows.append(row)
    if not rows:
        die("外部打分表里没有可用的突变体行")
    table = pd.DataFrame(rows)
    drift = float((table["composite"] - table["sum_terms"]).abs().max())
    if drift > 1e-3:
        warn("复合打分与各项贡献之和不一致，最大偏差 {:.4f}".format(drift))
    table["rank_ddg"] = table["ddg"].rank(ascending=False, method="first")
    table["rank_composite"] = table["composite"].rank(ascending=False, method="first").astype(int)
    return table.sort_values("composite", ascending=False).reset_index(drop=True)


def plot_rerank(table, outdir, top_k, segments, xlabel="composite score"):
    shown = table if top_k <= 0 else table.head(top_k)
    n_show = len(shown)
    fig_w = 9.2
    fig_h = max(3.4, RERANK_ROW_IN * n_show + 1.9)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=1.60 / fig_w, right=1 - 0.35 / fig_w,
                        top=1 - 1.25 / fig_h, bottom=1.05 / fig_h)

    ys = np.arange(n_show)[::-1]
    cum = np.zeros(n_show)
    hi = np.zeros(n_show)
    lo = np.zeros(n_show)
    for label, column, weight, color in segments:
        seg = weight * shown[column].astype(float).values
        ax.barh(ys, seg, left=cum, height=0.62, color=color, label=label)
        cum = cum + seg
        hi = np.maximum(hi, cum)
        lo = np.minimum(lo, cum)
    ax.axvline(0, color="#666666", lw=0.8, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels(shown["mutation"].astype(str).tolist(), fontsize=7.5)
    ax.set_ylim(-0.7, n_show - 0.3)
    span = max(hi.max(), 0.0) - min(lo.min(), 0.0)
    gap = 0.02 * span
    ax.set_xlim(min(lo.min(), 0.0) - 0.10 * span, max(hi.max(), 0.0) + 0.20 * span)
    for yi, top, bottom, tot in zip(ys, hi, lo, cum):
        if tot >= 0:
            ax.text(top + gap, yi, "{:+.2f}".format(tot), va="center", ha="left",
                    fontsize=7, color="#555555")
        else:
            ax.text(bottom - gap, yi, "{:+.2f}".format(tot), va="center", ha="right",
                    fontsize=7, color="#555555")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.tick_params(length=2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("Rank of Mutants", fontsize=13, pad=12)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center",
               bbox_to_anchor=(0.5, 0.008), ncol=min(len(segments), 5), frameon=False,
               fontsize=7.5, handlelength=1.1, columnspacing=1.6)

    out = os.path.join(outdir, "Rerank_Designs.pdf")
    save_figure(fig, out)
    plt.close(fig)
    print("Saved: {}".format(out))
    return out


def rerank_main(argv=None):
    args = rerank_parse_args(argv)
    if not os.path.exists(args.input):
        die("找不到输入 CSV: {}".format(args.input))
    if not os.path.exists(args.hotspots):
        die("找不到 hotspots 表: {}".format(args.hotspots))

    os.makedirs(args.outdir, exist_ok=True)
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = [args.font, "Helvetica", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["axes.linewidth"] = 0.8

    summary = pd.read_csv(args.input)
    if "mutation" not in summary.columns:
        die("CSV 必须有 'mutation' 列")
    hotspots = load_hotspots(args.hotspots)

    if args.score_csv:
        if not os.path.exists(args.score_csv):
            die("找不到外部打分表: {}".format(args.score_csv))
        terms = parse_terms(args.terms)
        table = build_table_fusion(summary, hotspots, args.name,
                                   args.score_csv, args.score_col, terms)
        segments = [(label, col, 1.0, C5[i % len(C5)])
                    for i, (col, label) in enumerate(terms)]
        xlabel = "composite score"
        print("使用外部复合打分 {}（{} 项）".format(
            os.path.basename(args.score_csv), len(terms)))
    else:
        table = build_table(summary, hotspots, args.name, args.w_struct)
        segments = [("Pythia-PPI ddG", "z_ddg", 1.0, C_DDG),
                    ("contact density", "z_contacts", args.w_struct, C_CONTACTS),
                    ("charge change", "z_dchg", args.w_struct, C_DCHG)]
        xlabel = "composite score"

    csv_out = os.path.join(args.outdir, "rerank_designs.csv")
    table.to_csv(csv_out, index=False)
    print("Saved: {}".format(csv_out))
    plot_rerank(table, args.outdir, args.top_k, segments, xlabel)

# ----------------------------------------------------------------------
# hotspots
# ----------------------------------------------------------------------
# WT 界面重要位点：在 WT relax 代表构象上算逐位点指标并排序

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M","SEC":"C","PYL":"K"}
RAD = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"SE":1.90,"P":1.80,"H":1.20}
HOTSPOTS_CHARGE = {"D":-1.0,"E":-1.0,"K":1.0,"R":1.0,"H":0.1}
BACKBONE = {"N","CA","C","O","OXT"}
PROBE = 1.4

def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]

def read_pdb(path):
    out = []
    for line in open(path, errors="replace"):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[16] not in (" ", "A"):
            continue
        aa = AA3.get(line[17:20].strip().upper())
        if aa is None:
            continue
        name = line[12:16].strip()
        el = (line[76:78].strip() or name[0]).upper()
        if el == "H":
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            resi = int(line[22:26])
        except ValueError:
            continue
        out.append((line[21], resi, aa, name, el, xyz))
    return out

def sasa_per_atom(xyz, rad, keep, points, probe=PROBE):
    n = len(xyz)
    area = np.zeros(n)
    rp = rad + probe
    for i in np.nonzero(keep)[0]:
        d2 = np.sum((xyz - xyz[i]) ** 2, axis=1)
        nb = np.nonzero(d2 < (rp[i] + rp) ** 2)[0]
        nb = nb[nb != i]
        pts = xyz[i] + points * rp[i]
        if len(nb):
            dd = np.sum((pts[:, None, :] - xyz[nb][None, :, :]) ** 2, axis=2)
            free = np.all(dd > (rp[nb] ** 2)[None, :], axis=1)
        else:
            free = np.ones(len(pts), bool)
        area[i] = 4 * np.pi * rp[i] ** 2 * free.mean()
    return area

def parse_plip(path):
    key = {"hydrogen_bonds":"hbond","hydrophobic_interactions":"hydrophobic",
           "salt_bridges":"saltbridge","pi_stacks":"pistack","water_bridges":"water"}
    out = {}
    if not path or not os.path.exists(path):
        return out
    for site in ET.parse(path).getroot().findall("bindingsite"):
        inter = site.find("interactions")
        if inter is None:
            continue
        for cont in inter:
            kind = key.get(cont.tag)
            if kind is None:
                continue
            for rec in cont:
                el = rec.find("resnr_lig")
                if el is None or el.text is None:
                    continue
                d = out.setdefault(int(el.text), {})
                d[kind] = d.get(kind, 0) + 1
    return out


def geom_polar(atoms, lig_idx, rec_idx):
    CHG = {("D", "OD1"): -1, ("D", "OD2"): -1, ("E", "OE1"): -1, ("E", "OE2"): -1,
           ("K", "NZ"): 1, ("R", "NE"): 1, ("R", "NH1"): 1, ("R", "NH2"): 1,
           ("H", "ND1"): 1, ("H", "NE2"): 1}
    POL = {"N", "O", "S"}
    xyz = np.array([a[5] for a in atoms], float)
    r_xyz = xyz[rec_idx]
    r_aa = [atoms[i][2] for i in rec_idx]
    r_name = [atoms[i][3] for i in rec_idx]
    r_el = [atoms[i][4] for i in rec_idx]
    r_q = np.array([CHG.get((a, n), 0) for a, n in zip(r_aa, r_name)], float)
    r_pol = np.array([e in POL for e in r_el])
    r_c = np.array([(e == "C" and n not in BACKBONE) for e, n in zip(r_el, r_name)])
    ids, r_id = {}, np.zeros(len(rec_idx), int)
    for j, i in enumerate(rec_idx):
        r_id[j] = ids.setdefault((atoms[i][0], atoms[i][1]), len(ids))
    acc = {}
    for i in lig_idx:
        d = np.sqrt(((r_xyz - xyz[i]) ** 2).sum(axis=1))
        s = acc.setdefault(atoms[i][1], {"hbond": set(), "saltbridge": set(), "hydrophobic": set()})
        near35, near40 = d <= 3.5, d <= 4.0
        if atoms[i][4] in POL:
            s["hbond"] |= set(r_id[near35 & r_pol].tolist())
        q1 = CHG.get((atoms[i][2], atoms[i][3]), 0)
        if q1:
            s["saltbridge"] |= set(r_id[near40 & (r_q * q1 < 0)].tolist())
        if atoms[i][4] == "C" and atoms[i][3] not in BACKBONE:
            s["hydrophobic"] |= set(r_id[near40 & r_c].tolist())
    return {k: {t: len(v) for t, v in d.items()} for k, d in acc.items()}


def z(v):
    v = np.asarray(v, float)
    s = v.std(ddof=0)
    return (v - v.mean()) / s if s > 0 else np.zeros_like(v)


def hotspots_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", required=True, help="WT 代表构象")
    ap.add_argument("--lig", default="A", help="突变链")
    ap.add_argument("--rec", default="B", help="伙伴链，可多链，如 BC")
    ap.add_argument("--plip", default=None, help="PLIP wt.xml（可选）")
    ap.add_argument("--polar-geom", action="store_true", help="没有 PLIP 时用几何判据算氢键/盐桥/疏水")
    ap.add_argument("--radius", type=float, default=8.0, help="界面位点半径")
    ap.add_argument("--top", type=int, default=15, help="图上展示的位点数")
    ap.add_argument("--keep-noncontact", action="store_true", help="keep shell residues without a 4.5 A contact")
    ap.add_argument("--npoints", type=int, default=100, help="SASA 球面采样点数")
    ap.add_argument("--label", default=None, help="图上标的体系名")
    ap.add_argument("--mark", default=None, help="逗号分隔的残基号：标记为上一轮已设计位点（可选）")
    ap.add_argument("--out", required=True, help="输出 CSV")
    ap.add_argument("--fig", default=None, help="输出 PNG（可选）")
    args = ap.parse_args(argv)

    atoms = read_pdb(args.pdb)
    if not atoms:
        sys.exit("%s 里没有可用的标准氨基酸重原子" % args.pdb)
    lig, rec = args.lig.strip().upper(), args.rec.strip().upper()
    if len(lig) != 1:
        sys.exit("--lig 只支持单条突变链；收到 %r" % args.lig)
    lig_idx = [i for i, a in enumerate(atoms) if a[0] == lig]
    rec_idx = [i for i, a in enumerate(atoms) if a[0] in rec]
    if not lig_idx or not rec_idx:
        sys.exit("链 %s / %s 没找到" % (lig, rec))

    xyz_all = np.array([a[5] for a in atoms], float)
    rad = np.array([RAD.get(a[4], 1.70) for a in atoms], float)
    points = fib_sphere(args.npoints)
    keep_lig = np.zeros(len(atoms), bool); keep_lig[lig_idx] = True
    sasa_cpx = sasa_per_atom(xyz_all, rad, keep_lig, points)
    sasa_iso = sasa_per_atom(xyz_all[lig_idx], rad[lig_idx], np.ones(len(lig_idx), bool), points)

    res = {}
    for j, i in enumerate(lig_idx):
        a = atoms[i]
        r = res.setdefault(a[1], {"aa": a[2], "sc_c": 0.0, "sc_i": 0.0, "all_c": 0.0, "all_i": 0.0,
                                  "has_sc": False, "xyz": []})
        r["xyz"].append(xyz_all[i])
        r["all_c"] += sasa_cpx[i]
        r["all_i"] += sasa_iso[j]
        if a[3] not in BACKBONE:
            r["sc_c"] += sasa_cpx[i]
            r["sc_i"] += sasa_iso[j]
            r["has_sc"] = True

    rec_xyz = xyz_all[rec_idx]
    rec_res = np.array([atoms[i][1] for i in rec_idx])
    plip = geom_polar(atoms, lig_idx, rec_idx) if args.polar_geom else parse_plip(args.plip)
    rows = []
    for resi, r in res.items():
        p = np.array(r["xyz"])
        d = np.sqrt(((p[:, None, :] - rec_xyz[None, :, :]) ** 2).sum(axis=2))
        mind = float(d.min())
        if mind > args.radius:
            continue
        dc = d.min(axis=0)
        ncon = int((dc < 4.5).sum())
        nres = int(len({rec_res[j] for j in np.nonzero(dc < 5.0)[0]}))
        # 埋藏 = 结合伙伴后失去的 SASA 比例；整残基（含主链）对 20 种残基一致可比，Gly 也不例外
        buried = 1.0 - r["all_c"] / r["all_i"] if r["all_i"] > 1e-6 else 0.0
        buried_sc = 1.0 - r["sc_c"] / r["sc_i"] if r["sc_i"] > 1e-6 else buried
        pl = plip.get(resi, {})
        q = HOTSPOTS_CHARGE.get(r["aa"], 0.0)
        rows.append(dict(resi=resi, aa=r["aa"], min_dist=round(mind, 3), n_contact_atoms=ncon,
                         n_partner_res=nres, buried=round(max(buried, 0.0), 3),
                         buried_sc=round(max(buried_sc, 0.0), 3),
                         hbond=pl.get("hbond", 0), saltbridge=pl.get("saltbridge", 0),
                         hydrophobic=pl.get("hydrophobic", 0), pistack=pl.get("pistack", 0),
                         charge=q, max_abs_dchg=max(abs(HOTSPOTS_CHARGE.get(x, 0.0) - q) for x in "ACDEFGHIKLMNPQRSTVWY")))
    if not args.keep_noncontact:
        rows = [r for r in rows if r["n_contact_atoms"] > 0]   # need at least one partner atom within 4.5 A
    if not rows:
        sys.exit("%.1f A 内没有 %s 链残基" % (args.radius, lig))

    contacts = np.array([r["n_contact_atoms"] for r in rows], float)
    buried = np.array([r["buried"] for r in rows], float)
    specific = np.array([r["hbond"] + 2 * r["saltbridge"] + 2 * r["pistack"] for r in rows], float)
    zc, zb, zp = z(np.log1p(contacts)), z(buried), z(np.log1p(specific))
    for r, a, b, c in zip(rows, zc, zb, zp):
        r["z_contacts"] = round(float(a), 3)
        r["z_buried"] = round(float(b), 3)
        r["z_specific"] = round(float(c), 3)
        r["hotspot_score"] = round(float(a + b + c), 3)
    rows.sort(key=lambda r: -r["hotspot_score"])
    for i, r in enumerate(rows):
        r["rank"] = i + 1

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    cols = ["rank", "resi", "aa", "hotspot_score", "z_contacts", "z_buried", "z_specific",
            "n_contact_atoms", "n_partner_res", "min_dist", "buried", "buried_sc", "hbond", "saltbridge",
            "hydrophobic", "pistack", "charge", "max_abs_dchg"]
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader(); w.writerows(rows)
    print("位点 %d 个（%s 链 %.1f A 壳层，%d 个有接触）-> %s"
          % (len(rows), lig, args.radius, int((contacts > 0).sum()), args.out))
    for r in rows[:10]:
        print("  %2d  %s%-4d score %5.2f  contacts %2d  buried %.2f  HB %d SB %d HY %d"
              % (r["rank"], r["aa"], r["resi"], r["hotspot_score"], r["n_contact_atoms"],
                 r["buried"], r["hbond"], r["saltbridge"], r["hydrophobic"]))
    if args.fig:
        draw(rows, args.fig, args)
    return 0


def draw(all_rows, path, args):
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    rows = all_rows[:args.top]
    marked = set()
    if args.mark:
        marked = {int(x) for x in args.mark.replace(" ", "").split(",") if x}
    n = len(rows)
    y = np.arange(n)[::-1]
    fig = plt.figure(figsize=(12.6, 0.40 * n + 1.25))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.45], wspace=0.035,
                          left=0.095, right=0.99, top=0.895, bottom=0.155)
    axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    for ax in (axA, axB):
        ax.set_ylim(-0.75, n + 0.45)

    comps = [("contacts", "z_contacts", "#2a6fdb"),
             ("buried", "z_buried", "#4c9f70"),
             ("specific", "z_specific", "#e08b1e")]
    pos = np.zeros(n); neg = np.zeros(n)
    for lab, key, col in comps:
        v = np.array([r[key] for r in rows], float)
        axA.barh(y, v, left=np.where(v >= 0, pos, neg), height=0.70, color=col, label=lab)
        pos = pos + np.where(v >= 0, v, 0.0)
        neg = neg + np.where(v < 0, v, 0.0)
    axA.axvline(0, color="#333333", lw=0.9)
    axA.set_yticks(y)
    axA.set_yticklabels(["%s%d" % (r["aa"], r["resi"]) for r in rows], fontsize=9.0)
    lo, hi = min(neg.min(), 0.0), max(pos.max(), 0.1)
    axA.set_xlim(lo - 0.30, hi + 1.55)
    for yi, r in zip(y, rows):
        axA.text(max(r["hotspot_score"], 0.0) + 0.12, yi, "%+.1f" % r["hotspot_score"],
                 va="center", fontsize=7.2, color="#333333")
    axA.set_xlabel("composite score", fontsize=9.0)
    axA.tick_params(axis="x", labelsize=8)
    for s in ["top", "right"]:
        axA.spines[s].set_visible(False)
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8.5,
               frameon=False, handlelength=1.0, columnspacing=1.4)

    def gz(key, rev=False):
        v = np.array([r[key] for r in all_rows], float)
        s = v.std(ddof=0)
        out = {}
        for r, zv in zip(all_rows, (v - v.mean()) / s if s > 0 else np.zeros_like(v)):
            out[int(r["resi"])] = -zv if rev else zv
        return out

    cmap = LinearSegmentedColormap.from_list("bwr", ["#2166ac", "#f7f7f7", "#b2182b"])
    cols = [("contacts", "n_contact_atoms", "%d", gz("n_contact_atoms")),
            ("buried", "buried", "%.2f", gz("buried")),
            ("H-bond", "hbond", "%d", gz("hbond")),
            ("salt", "saltbridge", "%d", gz("saltbridge")),
            ("hydrophobic", "hydrophobic", "%d", gz("hydrophobic")),
            ("min d (A)", "min_dist", "%.2f", gz("min_dist", rev=True)),
            ("max |dQ|", "max_abs_dchg", "%+.1f", gz("max_abs_dchg"))]
    for j, (head, key, fmt, zmap) in enumerate(cols):
        for yi, r in zip(y, rows):
            zv = zmap[int(r["resi"])]
            axB.add_patch(Rectangle((j - 0.46, yi - 0.40), 0.92, 0.80,
                                    facecolor=cmap((zv + 2.2) / 4.4), edgecolor="white", lw=1.0))
            axB.text(j, yi, fmt % r[key], ha="center", va="center", fontsize=8.0)
        axB.text(j, n + 0.02, head, ha="center", va="bottom", fontsize=7.8, color="#333333")

    jq = len(cols)
    qcol = {1.0: "#2a6fdb", -1.0: "#c0392b", 0.1: "#8e6cb0", 0.0: "#d9d9d9"}
    qtxt = {1.0: "+1", -1.0: "-1", 0.1: "+0.1", 0.0: "0"}
    for yi, r in zip(y, rows):
        q = round(r["charge"], 1)
        axB.add_patch(Rectangle((jq - 0.46, yi - 0.40), 0.92, 0.80, facecolor=qcol.get(q, "#d9d9d9"),
                                edgecolor="white", lw=1.0))
        axB.text(jq, yi, qtxt.get(q, "0"), ha="center", va="center", fontsize=8.0,
                 color="white" if abs(q) == 1.0 or q == 0.1 else "#333333")
    axB.text(jq, n + 0.02, "charge", ha="center", va="bottom", fontsize=7.8, color="#333333")

    if marked:
        jm = jq + 1
        for yi, r in zip(y, rows):
            hit = int(r["resi"]) in marked
            axB.plot([jm], [yi], marker="o", ms=4.8 if hit else 2.0, zorder=5,
                     color="#1b6b3a" if hit else "#d0d0d0")
        axB.text(jm, n + 0.02, "prev.", ha="center", va="bottom", fontsize=7.8, color="#333333")
    else:
        jm = jq

    axB.set_xlim(-0.55, jm + 0.55)
    axB.set_xticks([]); axB.set_yticks([])
    for s in axB.spines.values():
        s.set_visible(False)
    fig.text(0.5, 0.955, "WT interface hotspots", fontsize=13.5, color="#111111", ha="center")
    pdf_path, png_path = save_figure(fig, path)
    print("\u56fe -> %s | %s" % (png_path, pdf_path))

# ----------------------------------------------------------------------
# terms
# ----------------------------------------------------------------------
# 四个结构指标（iface / sc / contact / PLIP）在融合打分中的逐突变体贡献。

plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

TERMS = [("iface", "z_iface", "#4C72B0"),
         ("sc", "z_sc", "#DD8452"),
         ("contact", "z_cres", "#55A868"),
         ("interaction", "z_site", "#C44E52")]

def terms_main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--trim-out", required=True)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--name", default=None)
    ap.add_argument("--top-k", type=int, default=50)
    args = ap.parse_args(argv)

    res = args.outdir or os.path.join(args.trim_out, "result")
    name = args.name or os.path.basename(args.trim_out.rstrip("/")).split("_")[0]
    src = os.path.join(res, "fusion_scores.csv")
    rows = list(csv.DictReader(open(src)))
    rows.sort(key=lambda r: int(r["rank_fusion"]))
    if args.top_k:
        rows = rows[:args.top_k]
    n = len(rows)
    names = [r["name"] for r in rows]

    fig, ax = plt.subplots(figsize=(8.0, 0.32 * n + 2.1))
    ys = np.arange(n)[::-1]
    offs = np.linspace(0.30, -0.30, len(TERMS))
    h = 0.185
    handles = []
    for off, (label, col, color) in zip(offs, TERMS):
        vals = np.array([float(r[col]) for r in rows], float)
        b = ax.barh(ys + off, vals, height=h, color=color, label=label,
                    edgecolor="white", linewidth=0.4)
        handles.append(b)

    for i, y in enumerate(ys):
        if i % 2 == 1:
            ax.axhspan(y - 0.5, y + 0.5, color="#f7f7f7", zorder=0)
    ax.axvline(0, color="#444444", lw=0.9, zorder=3)
    ax.grid(axis="x", color="#e6e6e6", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.set_yticks(ys)
    ax.set_yticklabels(names, fontsize=7.2)
    ax.set_ylim(-0.62, n - 0.38)
    ax.tick_params(axis="x", labelsize=7.5, length=2.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("z", fontsize=8.5, labelpad=2)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_title("Contribution of structural features", fontsize=11.5, pad=8)
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo - 0.02 * (hi - lo), hi + 0.02 * (hi - lo))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.055),
              ncol=4, frameon=False, fontsize=8, handlelength=1.1,
              handleheight=0.9, columnspacing=1.6)
    fig.tight_layout()
    pdf = os.path.join(res, "Structure_Terms.pdf")
    save_figure(fig, pdf)
    plt.close(fig)
    print("Saved:", pdf)

# --------------------------------------------------------------------------
# dispatch
# --------------------------------------------------------------------------
PANELS = {
    "adapter": adapter_main,
    "bubble": bubble_main,
    "interaction": interaction_main,
    "hotspots": hotspots_main,
    "evaluate": evaluate_main,
    "rerank": rerank_main,
    "terms": terms_main,
}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__.strip())
        return 0 if argv else 2
    panel, rest = argv[0], argv[1:]
    fn = PANELS.get(panel)
    if fn is None:
        print("unknown panel %r; choose from: %s" % (panel, ", ".join(sorted(PANELS))), file=sys.stderr)
        return 2
    fn(rest)
    return 0


if __name__ == "__main__":
    sys.exit(main())