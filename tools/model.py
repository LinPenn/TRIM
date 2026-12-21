#!/usr/bin/env python3

import argparse
import csv
import datetime
import glob
import json
import math
import os
import re
import statistics
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

try:
    import numpy as np
except ImportError:
    np = None
try:
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
except ImportError:
    PDBParser = None
    ShrakeRupley = None

# ----------------------------------------------------------------------
# common

# TRIM 公共常量与纯函数。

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

# summary.csv 的列顺序：前六列沿用既有发表格式，metal_complexes 追加在最后。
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
    """把 PLIP/FoldX 的残基标签解析成 (chain, resnum, aa1)。

    兼容 QA24 / GlnA24 / A:24 / 24 等写法；无法解析时返回 (None, None, None)。
    """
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
    """标签里的残基编号，用于排序；取不到时返回 None。"""
    m = _RESNUM_RE.search(str(label))
    return int(m.group()) if m else None

# --------------------------------------------------------------------------- 日志
def common_log(msg):
    print("[TRIM] {}".format(msg), file=sys.stderr)

def warn(msg):
    print("[TRIM][警告] {}".format(msg), file=sys.stderr)

def common_die(msg):
    print("[TRIM][错误] {}".format(msg), file=sys.stderr)
    sys.exit(1)

# --------------------------------------------------------------------------- 突变体命名

def convert_mutation_name(raw_mut, wt_map):
    """<链><位置><突变AA> -> <WT AA><位置><突变AA>，例如 A24R + 24=>Q 得 Q24R。

    无法转换时原样返回。
    """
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
        common_die("目录 '{}' 下没有文件名包含 '{}' 的 CSV".format(directory, keyword))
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
# contacts

# 系综结构分析：界面接触占用率、埋藏面积、结构质检、侧链 rotamer。

# 只读 tmol 导出的全原子系综（ensemble/*.npz），纯 CPU，不依赖 GPU。
# 接触占用率 = 该残基对在多少个模型里出现（重原子 < cutoff）。
# 每个结构原子数不同，因此逐结构重建原子索引，再按残基键对齐。
# ----------------------------------------------------------------------

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.20, "P": 1.80, "F": 1.47}


def element(name):
    s = "".join(c for c in name if c.isalpha())
    if not s:
        return "C"
    if len(s) >= 2 and s[:2].upper() in ("CL", "BR", "NA", "MG", "ZN", "FE"):
        return s[:2].capitalize()
    return s[0].upper()


def radius(name):
    return RADII.get(element(name), 1.70)


def contacts_log(msg):
    print("[contacts %s] %s" % (datetime.datetime.now().strftime("%H:%M:%S"), msg), flush=True)


def read_queue(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def load_npz(path):
    z = np.load(path, allow_pickle=True)
    d = {k: z[k] for k in z.keys()}
    d["atom_name"] = d["atom_name"].astype(str)
    d["res_name"] = d["res_name"].astype(str)
    d["chain"] = d["chain"].astype(str)
    d["resseq"] = d["resseq"].astype(int)
    return d

def parse_pdb(path):
    names, chains, resis, xyz = [], [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                names.append(line[12:16].strip())
                chains.append(line[21])
                resis.append(int(line[22:26]))
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(names), np.array(chains), np.array(resis), np.array(xyz, dtype=np.float64)

def kabsch_apply(P, Q):
    pc = P.mean(0)
    qc = Q.mean(0)
    Pc = P - pc
    Qc = Q - qc
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    d = float(np.sign(np.linalg.det(U @ Vt)))
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    return R, qc - pc @ R

def contacts_rmsd(P, Q):
    return float(np.sqrt((((P - Q) ** 2).sum(1)).mean()))

def fibonacci_sphere(n):
    idx = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * idx / n)
    theta = math.pi * (1 + 5 ** 0.5) * idx
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], 1)

def sasa(coords, radii, probe=1.4, n_points=92):
    from scipy.spatial import cKDTree
    tree = cKDTree(coords)
    pts = fibonacci_sphere(n_points)
    maxr = float(radii.max())
    out = np.zeros(len(coords))
    for i in range(len(coords)):
        R = radii[i] + probe
        nb = [j for j in tree.query_ball_point(coords[i], R + maxr + 0.05) if j != i]
        if not nb:
            out[i] = 4 * math.pi * R * R
            continue
        nb = np.array(nb)
        sp = coords[i] + pts * R
        d = np.linalg.norm(sp[:, None, :] - coords[nb][None, :, :], axis=2)
        out[i] = 4 * math.pi * R * R * float((d > (radii[nb] + probe)[None, :]).all(1).mean())
    return out

def residue_index(chain, resseq):
    keys = list(zip(chain.tolist(), resseq.tolist()))
    uniq = sorted(set(keys))
    index = {k: i for i, k in enumerate(uniq)}
    return uniq, np.array([index[k] for k in keys], dtype=int)

def starts_of(idx, n):
    s = np.zeros(n, dtype=int)
    u = np.unique(idx)
    s[u] = np.searchsorted(idx, u)
    return s

def pair_matrices(coords, ri, li, srec, slig, nR, nL, cutoff):
    occ = np.zeros((nR, nL), dtype=bool)
    mind = np.full((nR, nL), 99.0, dtype=np.float32)
    B = coords[li]
    ends = np.append(srec[1:], len(ri))
    for i in range(nR):
        A = coords[ri[srec[i]:ends[i]]]
        D = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
        mind[i] = np.minimum.reduceat(D.min(0), slig)
        occ[i] = np.maximum.reduceat((D < cutoff).any(0).astype(np.int8), slig) > 0
    return occ, mind

def structure_maps(npz, rec, lig, cutoff):
    """对单个结构（多模型栈）算接触占用率"""
    names, chain, resseq = npz["atom_name"], npz["chain"], npz["resseq"]
    heavy = np.array([element(n) != "H" for n in names])
    inrec = np.array([c in rec for c in chain])
    inlig = np.array([c in lig for c in chain])
    ri = np.where(heavy & inrec)[0]
    li = np.where(heavy & inlig)[0]
    rkeys, rmap = residue_index(chain[ri], resseq[ri])
    lkeys, lmap = residue_index(chain[li], resseq[li])
    nR, nL = len(rkeys), len(lkeys)
    srec = starts_of(rmap, nR)
    slig = starts_of(lmap, nL)
    n_models = npz["coords"].shape[0]
    occ = np.zeros((nR, nL))
    mind = np.full((nR, nL), 99.0)
    clash = 0
    for m in range(n_models):
        p, d = pair_matrices(npz["coords"][m], ri, li, srec, slig, nR, nL, cutoff)
        occ += p
        np.minimum(mind, d, out=mind)
        if m % 10 == 0:
            cl = int((np.linalg.norm(npz["coords"][m][ri][:, None, :] - npz["coords"][m][li][None, :, :], axis=2) < 2.0).sum())
            clash = max(clash, cl)
    return occ / n_models, mind, rkeys, lkeys, clash

def realign(occ, mind, keys, ref_keys):
    """把某个结构的接触矩阵按参考残基键重组"""
    idx = {k: i for i, k in enumerate(keys)}
    out = np.zeros((len(ref_keys), occ.shape[1]))
    mo = np.full((len(ref_keys), mind.shape[1]), 99.0)
    rows = [idx[k] for k in ref_keys if k in idx]
    ridx = [i for i, k in enumerate(ref_keys) if k in idx]
    out[ridx, :] = occ[rows, :]
    mo[ridx, :] = mind[rows, :]
    return out, mo

def chi1(coords, names, chain, resseq, site_chain, site_resi):
    sel = np.where((chain == site_chain) & (resseq == site_resi))[0]
    if len(sel) == 0:
        return None
    nm = {names[i]: i for i in sel}
    for key in (("N", "CA", "CB", "CG"), ("N", "CA", "CB", "CG1"), ("N", "CA", "CB", "SG"),
                ("N", "CA", "CB", "OG"), ("N", "CA", "CB", "OG1")):
        if all(k in nm for k in key):
            break
    else:
        return None
    p0, p1, p2, p3 = (coords[nm[k]] for k in key)
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1n = b1 / (np.linalg.norm(b1) + 1e-9)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))

def bsa_models_of(npz, limit):
    n = npz["coords"].shape[0]
    step = max(1, n // limit)
    return list(range(0, n, step))[:limit]

def bsa_by_residue(npz, model, rec, lig):
    """单个模型里每个残基的埋藏面积（受体侧 + 配体侧），只统计重原子"""
    names, chain, resseq = npz["atom_name"], npz["chain"], npz["resseq"]
    heavy = np.array([element(n) != "H" for n in names])
    mrec = np.array([c in rec for c in chain])
    mlig = np.array([c in lig for c in chain])
    rr = np.array([radius(n) for n in names])
    ri = np.where(heavy & mrec)[0]
    li = np.where(heavy & mlig)[0]
    coords = npz["coords"][model].astype(np.float64)
    s_all = sasa(coords[heavy], rr[heavy])
    agg = {}
    if len(ri):
        b = np.clip(sasa(coords[ri], rr[ri]) - s_all[mrec[heavy]], 0, None)
        for a, v in zip(ri, b):
            k = (chain[a], int(resseq[a]))
            agg[k] = agg.get(k, 0.0) + float(v)
    if len(li):
        b = np.clip(sasa(coords[li], rr[li]) - s_all[mlig[heavy]], 0, None)
        for a, v in zip(li, b):
            k = (chain[a], int(resseq[a]))
            agg[k] = agg.get(k, 0.0) + float(v)
    return agg

def contacts_main(argv=None):
    ap = argparse.ArgumentParser(description="系综结构分析（接触占用率/埋藏面积/质检/rotamer）")
    ap.add_argument("--ensemble", required=True, help="……/tmol/ensemble 目录")
    ap.add_argument("--pdb", required=True, help="参考晶体结构")
    ap.add_argument("--queue", required=True, help="predict/model_queue.csv")
    ap.add_argument("--rec-chains", required=True)
    ap.add_argument("--lig-chains", required=True)
    ap.add_argument("--cutoff", type=float, default=4.5)
    ap.add_argument("--bsa-models", type=int, default=0, help="埋藏面积用几个模型（0=不算）")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rec = set(args.rec_chains.split(","))
    lig = set(args.lig_chains.split(","))

    wt = load_npz(os.path.join(args.ensemble, "wt.npz"))
    n_models = wt["coords"].shape[0]
    contacts_log("WT 系综 %d 个模型，%d 个原子" % (n_models, len(wt["atom_name"])))
    occ_wt, mind_wt, rkeys, lkeys, clash_wt = structure_maps(wt, rec, lig, args.cutoff)
    nR, nL = len(rkeys), len(lkeys)
    contacts_log("受体 %d 残基，配体 %d 残基；WT 接触对出现 %d，其中 >=0.9 的 %d，冲突 %d" % (
        nR, nL, int((occ_wt > 0).sum()), int((occ_wt >= 0.9).sum()), clash_wt))

    names, chain, resseq = wt["atom_name"], wt["chain"], wt["resseq"]
    An2, Ac2, Ar2, Axyz2 = parse_pdb(args.pdb)
    ca_idx = np.where(An2 == "CA")[0]
    ca_ref = {k: int(j) for j, k in zip(ca_idx, zip(Ac2[ca_idx], Ar2[ca_idx]))}
    ca_sel = np.where(names == "CA")[0]
    keys = list(zip(chain[ca_sel].tolist(), resseq[ca_sel].tolist()))
    keep = [i for i, k in enumerate(keys) if k in ca_ref]
    ref = np.array([Axyz2[ca_ref[keys[i]]] for i in keep])
    is_rec = np.array([keys[i][0] in rec for i in keep])
    dref = np.linalg.norm(ref[:, None, :] - ref[None, :, :], axis=2)
    close = dref < 10.0
    iface = (close & is_rec[:, None] & (~is_rec)[None, :]).any(1) | (close & (~is_rec)[:, None] & is_rec[None, :]).any(1)
    if len(keep) < len(keys):
        contacts_log("警告：%d 个 CA 在晶体里找不到对应" % (len(keys) - len(keep)))

    qc_rows = []
    for m in range(n_models):
        P = wt["coords"][m][ca_sel][keep]
        R, t = kabsch_apply(P, ref)
        P2 = P @ R + t
        qc_rows.append({"tag": "WT", "model": m, "global_rmsd": round(contacts_rmsd(P2, ref), 3),
                        "iface_rmsd": round(contacts_rmsd(P2[iface], ref[iface]), 3) if iface.any() else "",
                        "clash": clash_wt, "n_pairs": ""})
    contacts_log("WT 质检：global RMSD 中位 %.2f A，界面 %.2f A" % (
        np.median([r["global_rmsd"] for r in qc_rows]),
        np.median([r["iface_rmsd"] for r in qc_rows if r["iface_rmsd"] != ""])))

    queue = read_queue(args.queue)
    summary_rows, pair_rows, rot_rows, bsa_rows, bsa_sum_rows = [], [], [], [], []
    heavy_wt = np.array([element(n) != "H" for n in names])
    inrec = np.array([c in rec for c in chain])
    inlig = np.array([c in lig for c in chain])
    rr = np.array([radius(n) for n in names])

    iface_keys = {keys[i] for i in range(len(keys)) if iface[i]}
    wt_tot, wt_site = 0.0, {}
    if args.bsa_models > 0:
        aggs = [bsa_by_residue(wt, m, rec, lig) for m in bsa_models_of(wt, args.bsa_models)]
        wt_tot = sum(sum(a.values()) for a in aggs) / max(1, len(aggs))
        allk = set()
        for a in aggs:
            allk |= set(a)
        wt_site = {k: sum(a.get(k, 0.0) for a in aggs) / max(1, len(aggs)) for k in allk}
        contacts_log("WT 埋藏面积 %.1f A^2（%d 个模型）" % (wt_tot, len(aggs)))

    for row in queue:
        name = row["name"]
        f = os.path.join(args.ensemble, name + ".npz")
        if not os.path.exists(f):
            contacts_log("跳过 %s：没有系综文件" % name)
            continue
        mt = load_npz(f)
        if mt["coords"].shape[0] == 0:
            continue
        occ0, mind0, rk, lk, clash_mt = structure_maps(mt, rec, lig, args.cutoff)
        occ, mind = realign(occ0, mind0, rk, rkeys)
        d_occ = occ - occ_wt
        mask = (occ_wt >= 0.05) | (occ >= 0.05)
        n_lost = int((d_occ[mask] <= -0.5).sum())
        n_gain = int((d_occ[mask] >= 0.5).sum())
        site_chain, site_resi = row["chain"], int(row["resi"])
        if site_chain in rec:
            idx = [i for i, k in enumerate(rkeys) if k[1] == site_resi]
            site_lost = int((d_occ[idx, :] <= -0.5).sum()) if idx else 0
            site_gain = int((d_occ[idx, :] >= 0.5).sum()) if idx else 0
        else:
            idx = [j for j, k in enumerate(lkeys) if k[1] == site_resi]
            site_lost = int((d_occ[:, idx] <= -0.5).sum()) if idx else 0
            site_gain = int((d_occ[:, idx] >= 0.5).sum()) if idx else 0
        chi_vals = [c for c in (chi1(mt["coords"][m], mt["atom_name"], mt["chain"], mt["resseq"], site_chain, site_resi)
                                for m in range(mt["coords"].shape[0])) if c is not None]
        if chi_vals:
            rad = np.radians(chi_vals)
            mean_ang = math.degrees(math.atan2(np.sin(rad).mean(), np.cos(rad).mean()))
            spread = float((np.abs(np.angle(np.exp(1j * (rad - np.radians(mean_ang))))) * 180 / math.pi).mean())
            rot_rows.append({"name": name, "chain": site_chain, "resi": site_resi,
                             "chi1_mean": round(mean_ang, 1), "chi1_spread": round(spread, 1), "n": len(chi_vals)})
        summary_rows.append({"name": name, "chain": site_chain, "resi": site_resi, "wt": row["wt"], "mut": row["mut"],
                             "n_pairs_wt": int((occ_wt >= 0.5).sum()), "n_pairs_mt": int((occ >= 0.5).sum()),
                             "n_lost": n_lost, "n_gained": n_gain,
                             "sum_abs_docc": round(float(np.abs(d_occ[mask]).sum()), 2),
                             "site_lost": site_lost, "site_gained": site_gain, "clash_mt": clash_mt})
        ii, jj = np.where(mask)
        for i, j in zip(ii, jj):
            if abs(d_occ[i, j]) < 0.25 and occ_wt[i, j] >= 0.9 and occ[i, j] >= 0.9:
                continue
            pair_rows.append({"name": name, "rec_chain": rkeys[i][0], "rec_resi": rkeys[i][1],
                              "lig_chain": lkeys[j][0], "lig_resi": lkeys[j][1],
                              "occ_wt": round(float(occ_wt[i, j]), 2), "occ_mt": round(float(occ[i, j]), 2),
                              "d_occ": round(float(d_occ[i, j]), 2),
                              "min_dist_wt": round(float(mind_wt[i, j]), 2), "min_dist_mt": round(float(mind[i, j]), 2)})
        contacts_log("%s：接触对 %d→%d，丢失 %d 新增 %d，位点丢失 %d" % (
            name, int((occ_wt >= 0.5).sum()), int((occ >= 0.5).sum()), n_lost, n_gain, site_lost))

        m_ca = np.where(mt["atom_name"] == "CA")[0]
        m_keys = list(zip(mt["chain"][m_ca].tolist(), mt["resseq"][m_ca].tolist()))
        m_keep = [i for i, k in enumerate(m_keys) if k in ca_ref]
        if len(m_keep) >= 3:
            Pm = mt["coords"][0][m_ca][m_keep].astype(np.float64)
            Qm = np.array([Axyz2[ca_ref[m_keys[i]]] for i in m_keep])
            Rm, tm = kabsch_apply(Pm, Qm)
            Pm2 = Pm @ Rm + tm
            imask = np.array([m_keys[i] in iface_keys for i in m_keep])
            qc_rows.append({"tag": name, "model": 0, "global_rmsd": round(contacts_rmsd(Pm2, Qm), 3),
                            "iface_rmsd": round(contacts_rmsd(Pm2[imask], Qm[imask]), 3) if imask.any() else "",
                            "clash": clash_mt, "n_pairs": ""})

        if args.bsa_models > 0:
            picks = bsa_models_of(mt, args.bsa_models)
            aggs = [bsa_by_residue(mt, m, rec, lig) for m in picks]
            for m, agg in zip(picks, aggs):
                for (c, r), v in agg.items():
                    if v >= 1.0:
                        bsa_rows.append({"name": name, "model": m, "chain": c, "resi": r, "bsa": round(float(v), 1)})
            mt_tot = sum(sum(a.values()) for a in aggs) / max(1, len(aggs))
            mt_site = sum(a.get((site_chain, site_resi), 0.0) for a in aggs) / max(1, len(aggs))
            ws = wt_site.get((site_chain, site_resi), 0.0)
            bsa_sum_rows.append({"name": name, "chain": site_chain, "resi": site_resi,
                                 "wt": row["wt"], "mut": row["mut"], "n_models": len(aggs),
                                 "bsa_total_wt": round(wt_tot, 1), "bsa_total_mt": round(mt_tot, 1),
                                 "d_bsa_total": round(mt_tot - wt_tot, 1),
                                 "bsa_site_wt": round(ws, 1), "bsa_site_mt": round(mt_site, 1),
                                 "d_bsa_site": round(mt_site - ws, 1)})

    def dump(path, rows, fields):
        if not rows:
            return
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        contacts_log("写出 %s（%d 行）" % (path, len(rows)))

    dump(out / "mutation_structure.csv", summary_rows,
         ["name", "chain", "resi", "wt", "mut", "n_pairs_wt", "n_pairs_mt", "n_lost", "n_gained",
          "sum_abs_docc", "site_lost", "site_gained", "clash_mt"])
    dump(out / "pairs.csv", pair_rows,
         ["name", "rec_chain", "rec_resi", "lig_chain", "lig_resi", "occ_wt", "occ_mt", "d_occ",
          "min_dist_wt", "min_dist_mt"])
    dump(out / "qc.csv", qc_rows, ["tag", "model", "global_rmsd", "iface_rmsd", "clash", "n_pairs"])
    dump(out / "rotamers.csv", rot_rows, ["name", "chain", "resi", "chi1_mean", "chi1_spread", "n"])
    dump(out / "bsa.csv", bsa_rows, ["name", "model", "chain", "resi", "bsa"])
    dump(out / "bsa_summary.csv", bsa_sum_rows,
         ["name", "chain", "resi", "wt", "mut", "n_models", "bsa_total_wt", "bsa_total_mt", "d_bsa_total",
          "bsa_site_wt", "bsa_site_mt", "d_bsa_site"])

    with open(out / "summary.txt", "w") as fh:
        fh.write("界面残基对（重原子 < %.1f A）：出现 %d 对，占用率 >=0.9 的 %d 对\n" % (
            args.cutoff, int((occ_wt > 0).sum()), int((occ_wt >= 0.9).sum())))
        fh.write("WT 全局 CA RMSD 中位 %.2f A，界面 %.2f A\n" % (
            np.median([r["global_rmsd"] for r in qc_rows if r["tag"] == "WT"]),
            np.median([r["iface_rmsd"] for r in qc_rows if r["tag"] == "WT" and r["iface_rmsd"] != ""])))
        mt_iface = [r["iface_rmsd"] for r in qc_rows if r["tag"] != "WT" and r["iface_rmsd"] != ""]
        if mt_iface:
            fh.write("突变体界面 iRMSD 中位 %.2f A，最大 %.2f A\n" % (np.median(mt_iface), max(mt_iface)))
        if bsa_sum_rows:
            fh.write("埋藏面积：WT %.1f A^2，突变体 dBSA 中位 %+.1f A^2（%d 个）\n" % (
                wt_tot, np.median([r["d_bsa_total"] for r in bsa_sum_rows]), len(bsa_sum_rows)))
        fh.write("突变体 %d 个\n" % len(summary_rows))
        for r in sorted(summary_rows, key=lambda x: -x["sum_abs_docc"])[:10]:
            fh.write("  %-6s 接触 %d→%d 丢失 %d 新增 %d 位点丢失 %d  Σ|Δocc| %.2f\n" % (
                r["name"], r["n_pairs_wt"], r["n_pairs_mt"], r["n_lost"], r["n_gained"], r["site_lost"], r["sum_abs_docc"]))
    contacts_log("完成：%s" % out)

# ----------------------------------------------------------------------
# interface_rmsd

# 界面 CA RMSD 质检：relax 之后界面有没有发生偏移
# ----------------------------------------------------------------------

try:
    import numpy as np
except ImportError:
    np = None

MAX_REPORTED = 8

def parse_chains(text):
    chains = [c.strip().upper() for c in (text or "").split(",") if c.strip()]
    if not chains:
        common_die("链名不能为空: {!r}".format(text))
    return chains

def read_structure(path):
    ca, residues = {}, {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            if line[16] not in (" ", "A"):
                continue
            name = line[12:16].strip()
            element = line[76:78].strip().upper()
            if element == "H" or (not element and name.startswith("H")):
                continue
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            chain = line[21].strip().upper() or "A"
            try:
                resi = int(line[22:26])
            except ValueError:
                continue
            key = (chain, resi)
            residues.setdefault(key, []).append(xyz)
            if name == "CA":
                ca[key] = xyz
    return ca, residues

def interface_residues(residues, chains_a, chains_b, cutoff):
    """两条链组之间任一重原子 <= cutoff 的残基。"""
    atoms_a = [(k, np.asarray(v)) for k, v in residues.items() if k[0] in chains_a]
    atoms_b = [(k, np.asarray(v)) for k, v in residues.items() if k[0] in chains_b]
    if not atoms_a or not atoms_b:
        common_die("参考结构里找不到指定的链（{} / {}）".format(
            ",".join(chains_a), ",".join(chains_b)))
    iface = set()
    limit = cutoff * cutoff
    for keys, others in ((atoms_a, atoms_b), (atoms_b, atoms_a)):
        other_xyz = np.vstack([xyz for _, xyz in others])
        for key, xyz in keys:
            diff = other_xyz[:, None, :] - xyz[None, :, :]
            if (diff * diff).sum(axis=2).min() <= limit:
                iface.add(key)
    return iface

def kabsch_per_atom(mobile, target):
    mobile_c = mobile - mobile.mean(axis=0)
    target_c = target - target.mean(axis=0)
    u, _, vt = np.linalg.svd(mobile_c.T @ target_c)
    flip = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1.0, 1.0, flip]) @ u.T
    diff = (rotation @ mobile_c.T).T - target_c
    return np.sqrt((diff * diff).sum(axis=1))

def interface_rmsd_rmsd(values):
    return float(np.sqrt((np.asarray(values) ** 2).mean()))

def measure(ref_ca, ref_residues, model_path, chains_a, chains_b, cutoff):
    model_ca, _ = read_structure(model_path)
    shared = sorted(set(ref_ca) & set(model_ca))
    if len(shared) < 3:
        raise ValueError("与参考结构共有的 CA 不足 3 个（{} 个）".format(len(shared)))
    iface = interface_residues(ref_residues, chains_a, chains_b, cutoff)
    iface_shared = [key for key in shared if key in iface]
    if not iface_shared:
        raise ValueError("界面残基在模型里缺失（界面 {} 个）".format(len(iface)))
    target = np.asarray([ref_ca[key] for key in shared], dtype=float)
    mobile = np.asarray([model_ca[key] for key in shared], dtype=float)
    per_atom = kabsch_per_atom(mobile, target)
    index = {key: i for i, key in enumerate(shared)}
    iface_values = [per_atom[index[key]] for key in iface_shared]
    return {
        "n_ca": len(shared),
        "n_iface": len(iface_shared),
        "irmsd": interface_rmsd_rmsd(iface_values),
        "global_rmsd": interface_rmsd_rmsd(per_atom),
    }

def read_list(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                warn("跳过无法解析的模型清单行: {!r}".format(line))
                continue
            label, pdb = parts[0].strip(), parts[1].strip()
            if not pdb:
                continue
            rows.append((label, pdb))
    if not rows:
        common_die("模型清单为空: {}".format(path))
    return rows

def interface_rmsd_main(argv=None):
    parser = argparse.ArgumentParser(description="界面 CA RMSD 质检")
    parser.add_argument("--reference", required=True, help="参考结构")
    parser.add_argument("--list", required=True, help="模型清单 tsv：<分组名>\\t<pdb>")
    parser.add_argument("--receptor", required=True, help="受体链，逗号分隔")
    parser.add_argument("--ligand", required=True, help="配体链，逗号分隔")
    parser.add_argument("--cutoff", type=float, default=10.0, help="界面定义的重原子距离阈值 (A)")
    parser.add_argument("--warn", type=float, default=REARRANGED_THRESHOLD,
                        help="iRMSD 超过它标记 rearranged (A)")
    parser.add_argument("--out", required=True, help="输出 tsv")
    args = parser.parse_args(argv)

    if np is None:
        common_die("需要 numpy：请在该结构的 conda 环境里运行")
    for path in (args.reference, args.list):
        if not os.path.isfile(path):
            common_die("文件不存在: {}".format(path))

    chains_a = parse_chains(args.receptor)
    chains_b = parse_chains(args.ligand)
    ref_ca, ref_residues = read_structure(args.reference)
    if not ref_ca:
        common_die("参考结构里没有 CA: {}".format(args.reference))
    rows = read_list(args.list)

    header = ["group", "model", "n_ca", "n_iface", "iRMSD", "global_rmsd", "verdict"]
    out_rows, failed = [], []
    for label, pdb in rows:
        try:
            result = measure(ref_ca, ref_residues, pdb, chains_a, chains_b, args.cutoff)
        except (ValueError, OSError) as exc:
            failed.append("{}: {}".format(os.path.basename(pdb), exc))
            continue
        verdict = "rearranged" if result["irmsd"] > args.warn else "ok"
        out_rows.append([
            label, os.path.basename(pdb), result["n_ca"], result["n_iface"],
            "{:.3f}".format(result["irmsd"]), "{:.3f}".format(result["global_rmsd"]), verdict,
        ])

    if failed:
        warn("{} 个模型无法测量（前 {} 个：{}）".format(
            len(failed), MAX_REPORTED, "; ".join(failed[:MAX_REPORTED])))
    if not out_rows:
        common_die("没有任何模型可测量（参考结构链名是否正确？）")

    with open(args.out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(header) + "\n")
        for row in out_rows:
            f.write("\t".join(str(v) for v in row) + "\n")

    worst = max(out_rows, key=lambda row: float(row[4]))
    over = [row for row in out_rows if row[6] == "rearranged"]
    common_log("界面 CA RMSD: {} 个模型，最大 {} A（{}）；超 {} A 的有 {} 个 -> {}".format(
        len(out_rows), worst[4], worst[0], args.warn, len(over), args.out))
    return 0

# ----------------------------------------------------------------------
# plip_delta
# ----------------------------------------------------------------------

TYPES = [
    "hydrophobic_interactions",
    "hydrogen_bonds",
    "water_bridges",
    "salt_bridges",
    "pi_stacks",
    "pi_cation_interactions",
    "halogen_bonds",
    "metal_complexes",
]

def plip_delta_log(msg):
    print(f"[plip {time.strftime('%F %T')}] {msg}", flush=True)

def plip_delta_die(msg):
    print(f"[plip {time.strftime('%F %T')}] 错误: {msg}", file=sys.stderr, flush=True)
    sys.exit(1)

def plip_delta_parse_args(argv=None):
    ap = argparse.ArgumentParser(description="PLIP 互作变化")
    ap.add_argument("--pdb", required=True, help="原始复合物 PDB")
    ap.add_argument("--tmol-dir", required=True)
    ap.add_argument("--rec-chains", required=True)
    ap.add_argument("--lig-chains", required=True)
    ap.add_argument("--plip", required=True, help="plip 可执行文件")
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--outdir", required=True)
    return ap.parse_args(argv)

def collect_structures(tmol_dir):
    tmol_dir = Path(tmol_dir)
    wt_rep = tmol_dir / "wt" / "rep.pdb"
    wt_json = tmol_dir / "wt" / "rep.json"
    if not wt_rep.exists():
        plip_delta_die(f"找不到 WT 代表构象: {wt_rep}")
    items = [("WT", wt_rep, json.loads(wt_json.read_text()) if wt_json.exists() else {})]
    for mt_json in sorted((tmol_dir / "mt").glob("*/rep.json")):
        rep = mt_json.parent / "rep.pdb"
        if rep.exists():
            items.append((mt_json.parent.name, rep, json.loads(mt_json.read_text())))
    if len(items) < 2:
        plip_delta_die(f"tmol 目录下没有突变体代表构象: {tmol_dir}/mt")
    return items

def run_plip(plip, pdb, workdir, tag, chains_arg):
    pdb = Path(pdb).resolve()
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    xml = workdir / f"{tag}.xml"
    if xml.exists() and xml.stat().st_size > 0:
        return xml
    cmd = [plip, "-f", str(pdb), "-o", str(workdir), "--chains", chains_arg,
           "-qxy", "--name", tag]
    log_path = workdir / "plip.log"
    with open(log_path, "w") as logfh:
        proc = subprocess.run(cmd, cwd=str(workdir), stdout=logfh, stderr=subprocess.STDOUT)
    if proc.returncode != 0 or not xml.exists():
        tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-25:])
        raise RuntimeError(f"PLIP 失败（{tag}, exit={proc.returncode}）\n{tail}")
    return xml

def parse_xml(xml_path, tag):
    root = ET.parse(xml_path).getroot()
    rows = []
    for site in root.iter("bindingsite"):
        for inter in site.iter("interactions"):
            for container in list(inter):
                itype = container.tag
                if itype == "id":
                    continue
                for item in list(container):
                    def text(field):
                        node = item.find(field)
                        return node.text.strip() if node is not None and node.text else ""
                    rows.append({
                        "structure": tag,
                        "itype": itype,
                        "resnr": text("resnr"),
                        "restype": text("restype"),
                        "reschain": text("reschain"),
                        "resnr_lig": text("resnr_lig"),
                        "restype_lig": text("restype_lig"),
                        "reschain_lig": text("reschain_lig"),
                        "dist": text("dist"),
                    })
    return rows

def plip_delta_main(argv=None):
    args = plip_delta_parse_args(argv)
    outdir = Path(args.outdir)
    work_root = outdir / "work"
    outdir.mkdir(parents=True, exist_ok=True)

    items = collect_structures(args.tmol_dir)
    plip_delta_log(f"{len(items)} 个结构（含 WT）跑 PLIP，并发 {args.jobs}")
    chains_arg = json.dumps([[c] for c in args.rec_chains.split(",")] +
                            [[c] for c in args.lig_chains.split(",")])

    xmls = {}
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = {pool.submit(run_plip, args.plip, pdb, work_root / tag, tag, chains_arg): tag
                   for tag, pdb, _ in items}
        for fut in as_completed(futures):
            tag = futures[fut]
            try:
                xmls[tag] = fut.result()
            except Exception as exc:
                plip_delta_die(str(exc))
            plip_delta_log(f"  {tag} 完成")

    all_rows = []
    for tag, _, _ in items:
        all_rows.extend(parse_xml(xmls[tag], tag))

    inter_path = outdir / "interactions.csv"
    with open(inter_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["structure", "itype", "resnr", "restype", "reschain",
                                                "resnr_lig", "restype_lig", "reschain_lig", "dist"])
        writer.writeheader()
        writer.writerows(all_rows)

    def count(rows, mut_chain=None, resi=None):
        counts = {}
        for row in rows:
            if mut_chain is not None:
                hit = (row["reschain"] == mut_chain and row["resnr"] == str(resi)) or\
                      (row["reschain_lig"] == mut_chain and row["resnr_lig"] == str(resi))
                if not hit:
                    continue
            counts[row["itype"]] = counts.get(row["itype"], 0) + 1
        return counts

    by_struct = {}
    for row in all_rows:
        by_struct.setdefault(row["structure"], {}).setdefault(row["itype"], 0)
        by_struct[row["structure"]][row["itype"]] += 1

    counts_path = outdir / "counts.csv"
    with open(counts_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["structure"] + TYPES + ["total"])
        for tag, _, _ in items:
            c = by_struct.get(tag, {})
            writer.writerow([tag] + [c.get(t, 0) for t in TYPES] + [sum(c.values())])

    wt_rows = [r for r in all_rows if r["structure"] == "WT"]
    delta_path = outdir / "plip_delta.csv"
    meta = {tag: info for tag, _, info in items}
    with open(delta_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["name", "chain", "resi", "wt", "mut", "itype",
                         "wt_total", "mt_total", "delta_total", "wt_site", "mt_site", "delta_site"])
        for tag, _, info in items[1:]:
            mt_rows = [r for r in all_rows if r["structure"] == tag]
            chain = info.get("chain", "")
            resi = info.get("resi", "")
            wt_all = count(wt_rows)
            mt_all = count(mt_rows)
            wt_site = count(wt_rows, chain, resi)
            mt_site = count(mt_rows, chain, resi)
            for itype in TYPES:
                writer.writerow([tag, chain, resi, info.get("wt", ""), info.get("mut", ""), itype,
                                 wt_all.get(itype, 0), mt_all.get(itype, 0),
                                 mt_all.get(itype, 0) - wt_all.get(itype, 0),
                                 wt_site.get(itype, 0), mt_site.get(itype, 0),
                                 mt_site.get(itype, 0) - wt_site.get(itype, 0)])

    plip_delta_log(f"完成：{inter_path}（{len(all_rows)} 条互作）、{counts_path}、{delta_path}")
    return 0

# ----------------------------------------------------------------------
# struct_features

# 每个 medoid 结构的局部结构特征：SASA（侧链/界面埋藏）、几何接触、包埋密度、二级结构。
# ----------------------------------------------------------------------

struct_features_TRIM = Path(__file__).resolve().parents[1]
OUT = struct_features_TRIM / "out" / "plip_medoid" / "struct_features.csv"
SYSTEMS = ["1BE9", "1FCC", "1GC1", "1RZJ", "5WER", "8U4O"]
struct_features_BACKBONE = {"N", "CA", "C", "O", "OXT"}

PARSER = PDBParser(QUIET=True) if PDBParser is not None else None
SR = ShrakeRupley(n_points=100) if ShrakeRupley is not None else None

def get_res(chain, resi):
    for icode in (" ", "", "A", "B"):
        try:
            return chain[(" ", resi, icode)]
        except KeyError:
            continue
    raise KeyError("residue %s not found in chain %s" % (resi, chain.id))

def coords(res):
    return np.array([a.coord for a in res], dtype=float)

def sasa_of(structure):
    SR.compute(structure, level="R")
    return sum(r.sasa for r in structure.get_residues())

def features(pdb, chain_id, resi):
    st = PARSER.get_structure("m", pdb)
    model = st[0]
    chains = [c.id for c in model]
    rec = model[chain_id]
    lig_id = [c for c in chains if c != chain_id]
    lig_id = lig_id[0] if lig_id else None
    total_complex = sasa_of(st)

    res = get_res(rec, resi)
    sc_atoms = [a for a in res if a.get_name() not in struct_features_BACKBONE]
    sc_sasa = sum(a.sasa for a in sc_atoms)
    sc_sasa_phobic = sum(a.sasa for a in sc_atoms if a.element in ("C", "S"))
    res_sasa = res.sasa
    sc_xyz = np.array([a.coord for a in sc_atoms], dtype=float)

    n_ca = n_cr = 0
    min_d = float("nan")
    if lig_id is not None:
        lig_atoms = [a for a in model[lig_id].get_atoms() if a.element != "H"]
        lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
        d = np.linalg.norm(sc_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
        min_d = float(d.min())
        n_ca = int((d < 4.5).sum())
        hit = np.where((d < 5.0).any(axis=1))[0]
        n_cr = len({lig_atoms[j].get_parent().id[1] for j in hit})

    own = [a for a in rec.get_atoms() if a.get_parent().id[1] != resi and a.element != "H"]
    own_xyz = np.array([a.coord for a in own], dtype=float)
    dens = int((np.linalg.norm(sc_xyz[:, None, :] - own_xyz[None, :, :], axis=2) < 6.0).sum())

    # 单链 SASA：受体单独 / 配体单独
    st2 = PARSER.get_structure("a", pdb)
    if lig_id is not None:
        st2[0].detach_child(lig_id)
    sasa_rec = sasa_of(st2)
    sc_sasa_free = sum(a.sasa for a in get_res(st2[0][chain_id], resi)
                       if a.get_name() not in struct_features_BACKBONE)
    if lig_id is not None:
        st3 = PARSER.get_structure("b", pdb)
        st3[0].detach_child(chain_id)
        sasa_lig = sasa_of(st3)
        bsa = sasa_rec + sasa_lig - total_complex
    else:
        bsa = float("nan")

    return {
        "sc_sasa": round(sc_sasa, 2),
        "sc_sasa_phobic": round(sc_sasa_phobic, 2),
        "res_sasa": round(res_sasa, 2),
        "sc_sasa_free": round(sc_sasa_free, 2),
        "iface_burial": round(sc_sasa_free - sc_sasa, 2),
        "bsa": round(bsa, 1),
        "n_contact_atoms": n_ca,
        "n_contact_res": n_cr,
        "min_dist": round(min_d, 2) if min_d == min_d else "NA",
        "n_density": dens,
        "n_sc_atoms": len(sc_atoms),
    }


# ----------------------------------------------------------------------
# score_fusion

# 单体系五打分器：Pythia-PPI DDG + iface + sc + contact + PLIP。
# ----------------------------------------------------------------------

score_fusion_TRIM = Path(__file__).resolve().parents[1]

COLS = ["rank_fusion", "rank_pythia", "delta_rank", "name", "chain", "resi", "wt", "mut",
        "score", "z_py", "z_iface", "z_sc", "z_site", "z_cres",
        "binding_ddg", "iface_burial", "sc_sasa", "d_site", "d_cres"]

def zs(vals):
    m = statistics.fmean(vals)
    sd = statistics.pstdev(vals)
    if sd == 0:
        return [0.0] * len(vals)
    return [(v - m) / sd for v in vals]

def load_queue(path):
    return list(csv.DictReader(open(path, newline="")))

def load_sites(path):
    """PLIP 位点互作总数：{name: (wt_site, mt_site)}，8 类相加。"""
    acc = {}
    for r in csv.DictReader(open(path, newline="")):
        w, m = acc.get(r["name"], (0.0, 0.0))
        acc[r["name"]] = (w + float(r["wt_site"]), m + float(r["mt_site"]))
    return acc

def score_fusion_main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", required=True)
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--trim-out", default=None, help="体系输出目录，默认 out/<system>_out")
    args = ap.parse_args(argv)

    out = Path(args.trim_out) if args.trim_out else score_fusion_TRIM / "out" / (args.system + "_out")
    queue = load_queue(out / "predict" / "model_queue.csv")
    pdir = out / "plip_medoid" / "pdb"
    tmol = out / "tmol"
    use_tmol = not (pdir / "wt.pdb").exists()
    sites = load_sites(out / "plip" / "plip_delta.csv")

    def struct_path(name):
        if use_tmol:
            if name == "wt":
                return str(tmol / "wt" / "rep.pdb")
            return str(tmol / "mt" / name / "rep.pdb")
        return str(pdir / (name + ".pdb"))

    wt_feat = {}

    def wt_of(chain_id, resi):
        key = (chain_id, int(resi))
        if key not in wt_feat:
            wt_feat[key] = features(struct_path("wt"), chain_id, key[1])
        return wt_feat[key]

    rows = []
    for r in queue:
        name = r["name"]
        if name not in sites:
            continue
        f = features(struct_path(name), r["chain"], int(r["resi"]))
        wf = wt_of(r["chain"], r["resi"])
        wt_site, mt_site = sites[name]
        rows.append({
            "name": name, "chain": r["chain"], "resi": int(r["resi"]),
            "wt": r["wt"], "mut": r["mut"],
            "binding_ddg": float(r["binding_ddg"]),
            "iface_burial": wf["iface_burial"],
            "sc_sasa": wf["sc_sasa"],
            "d_site": abs(mt_site - wt_site),
            "d_cres": abs(f["n_contact_res"] - wf["n_contact_res"]),
        })

    py = zs([r["binding_ddg"] for r in rows])
    iface = zs([r["iface_burial"] for r in rows])
    sc = [-v for v in zs([r["sc_sasa"] for r in rows])]
    site = zs([r["d_site"] for r in rows])
    cres = zs([r["d_cres"] for r in rows])
    for i, r in enumerate(rows):
        r["z_py"], r["z_iface"], r["z_sc"] = py[i], iface[i], sc[i]
        r["z_site"], r["z_cres"] = site[i], cres[i]
        r["score"] = py[i] + iface[i] + sc[i] + site[i] + cres[i]

    order = sorted(range(len(rows)), key=lambda i: (-rows[i]["score"], -rows[i]["binding_ddg"]))
    by_py = sorted(range(len(rows)), key=lambda i: (-rows[i]["binding_ddg"], -rows[i]["score"]))
    rank_py = {i: k + 1 for k, i in enumerate(by_py)}
    for k, i in enumerate(order):
        rows[i]["rank_fusion"] = k + 1
        rows[i]["rank_pythia"] = rank_py[i]
        rows[i]["delta_rank"] = rank_py[i] - (k + 1)

    res = out / "result"
    res.mkdir(parents=True, exist_ok=True)
    csv_path = res / "fusion_scores.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for i in order:
            r = rows[i]
            w.writerow({k: (round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in COLS})

    top = [rows[i] for i in order[:args.top]]
    lines = ["# %s：Pythia-PPI DDG + iface + sc + contact + PLIP 的融合排序" % args.system, "",
             "候选 %d 个（全部已建模突变体）；五项在体系内 z 化后等权相加，并列按 Pythia 分数降序。" % len(rows),
             "", "| 融合名次 | Pythia 名次 | 变化 | 突变 | 总分 | DDG | iface | sc | PLIP | contact | 原始 DDG | 原始 ｜Δ位点｜ | 原始 ｜Δ接触残基｜ |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in top:
        lines.append("| %d | %d | %+d | %s%s%s | %+.2f | %+.2f | %+.2f | %+.2f | %+.2f | %+.2f | %.3f | %.0f | %d |" % (
            r["rank_fusion"], r["rank_pythia"], r["delta_rank"], r["wt"], r["resi"], r["mut"],
            r["score"], r["z_py"], r["z_iface"], r["z_sc"], r["z_site"], r["z_cres"],
            r["binding_ddg"], r["d_site"], r["d_cres"]))
    md_path = res / ("fusion_top%d.md" % args.top)
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", csv_path, len(rows), "rows;", md_path)
    for r in top[:5]:
        print(r["rank_fusion"], r["name"], round(r["score"], 3))

# ----------------------------------------------------------------------
# summary
# ----------------------------------------------------------------------

def summary_log(msg):
    print(f"[summary {time.strftime('%F %T')}] {msg}", flush=True)

def summary_die(msg):
    print(f"[summary {time.strftime('%F %T')}] 错误: {msg}", file=sys.stderr, flush=True)
    sys.exit(1)

def summary_read_csv(path, delimiter=None):
    if not Path(path).exists():
        return []
    if delimiter is None:
        delimiter = "\t" if str(path).endswith(".tsv") else ","
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))

def summary_fnum(text, default=None):
    try:
        return float(text)
    except (TypeError, ValueError):
        return default

def summary_main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--trim-out", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    out = Path(args.trim_out)
    result = Path(args.outdir)
    result.mkdir(parents=True, exist_ok=True)

    queue = summary_read_csv(out / "predict" / "model_queue.csv")
    if not queue:
        summary_die(f"没有建模队列: {out}/predict/model_queue.csv")
    stats = {}
    stats_path = out / "predict" / "predict_stats.json"
    if stats_path.exists():
        stats = json.loads(stats_path.read_text())

    n_sites = len(summary_read_csv(out / "design" / "sites.csv"))
    dg_rows = {row["name"]: row for row in summary_read_csv(out / "tmol" / "dg_bind.csv")}
    rmsd_rows = {row.get("name") or row.get("group"): row for row in summary_read_csv(out / "tmol" / "rmsd.tsv")}
    plip_delta = summary_read_csv(out / "plip" / "plip_delta.csv")
    struct_rows = {row["name"]: row for row in summary_read_csv(out / "structure" / "mutation_structure.csv")}
    bsa_rows = {row["name"]: row for row in summary_read_csv(out / "structure" / "bsa_summary.csv")}

    site_delta = {}
    total_delta = {}
    for row in plip_delta:
        name = row["name"]
        total_delta[name] = total_delta.get(name, 0) + int(row["delta_total"] or 0)
        site_delta[name] = site_delta.get(name, 0) + int(row["delta_site"] or 0)

    cols = ["rank", "name", "chain", "resi", "wt", "mut",
            "binding_ddg_pred", "stability_ddg_pred",
            "dg_bind_tmol", "ddg_bind_tmol", "ddg_total_tmol", "rep_score_tmol",
            "irmsd", "rmsd_flag", "plip_total_delta", "plip_site_delta", "plip_lost_site_contacts",
            "n_pairs_lost", "n_pairs_gained", "site_lost", "site_gained", "sum_abs_docc", "d_bsa_site"]
    rows = []
    for idx, entry in enumerate(queue, start=1):
        name = entry.get("name") or ("%s%s%s" % (entry["wt"], entry["resi"], entry["mut"]))
        dg = dg_rows.get(name, {})
        rmsd = rmsd_rows.get(name, {})
        irmsd = summary_fnum(rmsd.get("irmsd") or rmsd.get("iRMSD"))
        st = struct_rows.get(name, {})
        bsa = bsa_rows.get(name, {})
        row = {
            "rank": entry.get("rank") or idx,
            "name": name,
            "chain": entry["chain"],
            "resi": entry["resi"],
            "wt": entry["wt"],
            "mut": entry["mut"],
            "binding_ddg_pred": entry.get("binding_ddg", ""),
            "stability_ddg_pred": entry.get("stability_ddg", ""),
            "dg_bind_tmol": dg.get("dg_bind", ""),
            "ddg_bind_tmol": dg.get("ddg_bind_tmol", ""),
            "ddg_total_tmol": dg.get("ddg_total_tmol", ""),
            "rep_score_tmol": dg.get("rep_score", ""),
            "irmsd": "" if irmsd is None else f"{irmsd:.3f}",
            "rmsd_flag": "rearranged" if irmsd is not None and irmsd > 1.0 else "",
            "plip_total_delta": total_delta.get(name, ""),
            "plip_site_delta": site_delta.get(name, ""),
            "plip_lost_site_contacts": int(site_delta.get(name, 0) < 0),
            "n_pairs_lost": st.get("n_lost", ""),
            "n_pairs_gained": st.get("n_gained", ""),
            "site_lost": st.get("site_lost", ""),
            "site_gained": st.get("site_gained", ""),
            "sum_abs_docc": st.get("sum_abs_docc", ""),
            "d_bsa_site": bsa.get("d_bsa_site", ""),
        }
        rows.append(row)

    table = result / "interaction_summary.csv"
    with open(table, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)

    n = len(rows)
    rearranged = sum(1 for r in rows if r["rmsd_flag"])
    strengthened = sum(1 for r in rows if summary_fnum(r["ddg_bind_tmol"]) is not None and summary_fnum(r["ddg_bind_tmol"]) <= 0)
    lost = sum(1 for r in rows if r["plip_lost_site_contacts"])
    wt = dg_rows.get("WT", {})
    lost_pairs = sum(int(summary_fnum(r["n_pairs_lost"], 0)) for r in rows)
    bsa_vals = [v for v in (summary_fnum(r["d_bsa_site"]) for r in rows) if v is not None and abs(v) >= 0.5]
    bsa_text = (f"{sorted(bsa_vals)[len(bsa_vals) // 2]:+.1f} A^2（{len(bsa_vals)}/{n} 个位点有变化）"
                if bsa_vals else "（无）")

    lines = [
        "TRIM 运行摘要",
        f"生成时间: {time.strftime('%F %T')}",
        f"输出目录: {out}",
        "",
        "预测阶段",
        f"  位点数: {n_sites}  候选突变: {stats.get('mutations_total', '?')}",
        f"  通过稳定性阈值: {stats.get('passed_stability', '?')}  结合减弱: {stats.get('binding_positive', '?')}（阈值 stability_ddg <= {stats.get('stab_max', '?')}）",
        f"  进入建模: {n}",
        "",
        "建模阶段（tmol）",
        f"  WT dG_bind: {wt.get('dg_bind', '?')}（代表构象分数 {wt.get('rep_score', '?')}）",
        f"  突变体 dG_bind 中位数: "
        f"{sorted(summary_fnum(r['dg_bind_tmol'], 0.0) for r in rows)[n // 2]:.2f}" if n else "  无突变体",
        f"  ΔΔG_bind 为负（结合增强）的突变: {strengthened}/{n}",
        f"  界面漂移 > 1.0 Å 标记 rearranged: {rearranged}/{n}",
        "",
        "互作阶段（PLIP，代表构象）",
        f"  位点互作净减少的突变: {lost}/{n}",
        "",
        "结构分析（系综）",
        f"  接触占用率下降 >=0.5 的残基对合计: {lost_pairs}",
        f"  突变位点埋藏面积变化（中位）: {bsa_text}",
        "",
        f"明细: {table}",
    ]
    (result / "run_summary.txt").write_text("\n".join(lines) + "\n")
    summary_log(f"完成：{table}（{n} 个突变体）")
    return 0

# ----------------------------------------------------------------------
# plots
# ----------------------------------------------------------------------

def plots_log(msg):
    print(f"[plots {time.strftime('%F %T')}] {msg}", flush=True)

def plots_read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))

def plots_fnum(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None

def plots_main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--trim-out", required=True)
    ap.add_argument("--result-dir", required=True)
    ap.add_argument("--font", default="Arial")
    ap.add_argument("--lig-chains", default="A")
    ap.add_argument("--rec-chains", default="B")
    ap.add_argument("--top-k", type=int, default=0)
    args = ap.parse_args(argv)

    out = Path(args.trim_out)
    result = Path(args.result_dir)
    result.mkdir(parents=True, exist_ok=True)

    rows = plots_read_csv(result / "interaction_summary.csv")
    if not rows:
        sys.exit("没有 interaction_summary.csv 可作图")

    # ---------------- 五张流程图（tools/figures.py <panel>） ----------------
    figures = Path(__file__).resolve().parent / "figures.py"
    figdata = out / "figdata"
    py = sys.executable
    font = args.font
    name = out.name[:-4] if out.name.endswith("_out") else out.name

    def run(desc, cmd):
        cmd = [str(c) for c in cmd]
        plots_log("{} -> {}".format(desc, " ".join(cmd[-2:])))
        r = subprocess.run(cmd, capture_output=True, text=True)
        tail = (r.stdout or "").strip().splitlines()[-3:]
        for line in tail:
            plots_log("  " + line)
        if r.returncode != 0:
            err = (r.stderr or "").strip().splitlines()
            plots_log("  [失败] {}".format(err[-1][:300] if err else "无 stderr"))
            return False
        return True

    run("整理图输入", [py, figures, "adapter", "--trim-out", out, "--name", name,
                     "--outdir", figdata])

    ok = {}
    ok["气泡热图 Bubble_Heatmap.pdf"] = run("气泡热图", [
        py, figures, "bubble", "-d", figdata,
        "--binding-file", figdata / "binding_wide.csv",
        "--stability-file", figdata / "stability_wide.csv",
        "--wt-file", figdata / "wt_map.csv",
        "-o", result / "Bubble_Heatmap.pdf", "--font", font])
    ok["弦图 Chord_Interaction.pdf"] = run("互作弦图", [
        py, figures, "interaction", "-p", figdata / ("PLIP_" + name),
        "-o", result / "Chord_Interaction.pdf",
        "-e", args.lig_chains, "-eo", figdata / (name + "_chain" + args.lig_chains.upper() + "_residues.txt"),
        "--font", font])
    ok["WT 热点 WT_Hotspots.png/.pdf"] = run("WT 界面热点", [
        py, figures, "hotspots", "--pdb", out / "tmol" / "wt" / "rep.pdb",
        "--polar-geom", "--keep-noncontact",
        "--lig", args.lig_chains, "--rec", args.rec_chains,
        "--radius", "8.0", "--top", "15", "--label", name,
        "--out", figdata / "wt_hotspots.csv", "--fig", result / "WT_Hotspots.png"])
    ok["互作条数 Interaction_Analysis.pdf"] = run("互作条数", [
        py, figures, "evaluate", "-i", figdata / "interaction_summary_fig.csv",
        "-o", result, "-n", name, "--font", font])
    rerank_args = [
        py, figures, "rerank", "-n", name,
        "-i", figdata / "interaction_summary_fig.csv",
        "--hotspots", figdata / "wt_hotspots.csv",
        "-o", result, "--top-k", str(args.top_k), "--font", font]
    fusion_csv = result / "fusion_scores.csv"
    if fusion_csv.exists():
        rerank_args += ["--score-csv", str(fusion_csv), "--score-col", "score"]
    else:
        plots_log("未找到 fusion_scores.csv，重排名退回内置公式（ddG + 接触密度 + |Δ电荷|）")
    ok["重排名 Rerank_Designs.pdf"] = run("重排名", rerank_args)

    if fusion_csv.exists():
        ok["结构指标 Structure_Terms.pdf"] = run("四结构指标", [
            py, figures, "terms",
            "--trim-out", out, "--outdir", result, "--name", name,
            "--top-k", str(args.top_k or 0)])
    else:
        plots_log("未找到 fusion_scores.csv，跳过 Structure_Terms.pdf")
    bad = [k for k, v in ok.items() if not v]
    if bad:
        plots_log("未生成的图：" + "、".join(bad))
    plots_log("完成：{}".format("、".join(ok)))
    plots_log("输出目录：{}".format(result))
    return 0

# ----------------------------------------------------------------------
# progress

# 实时查看 tmol 建模进度：解析日志 + 读取已完成突变体的 rep.json。
# ----------------------------------------------------------------------

RE_TS = re.compile(r"\[tmol (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\]")
RE_BATCH = re.compile(r"relax (\d+)/(\d+).*?本批 (\d+) 个 ([\d.]+)s")
RE_HB = re.compile(r"\.\.\.第 (\d+)-(\d+) 个仍在计算（已 ([\d.]+) 分）")
RE_MT = re.compile(r"\]\s+(\S+)（([^）]*)）突变 \+ relax ×(\d+)")
RE_MT_DONE = re.compile(r"\]\s+(\S+) 完成：代表构象 model (\d+)，dG_bind ([-\d.]+)（Δ ([+-][\d.]+)），(\d+)s")
RE_WT_START = re.compile(r"\]\s+WT 系综：relax ×(\d+)")
RE_WT_DONE = re.compile(r"\]\s+WT 代表构象 model (\d+)（分数 ([-\d.]+)），dG_bind ([-\d.]+) REU，(\d+)s")


def parse_logs(paths):
    events = []
    for path in paths:
        if not Path(path).exists():
            continue
        for line in Path(path).read_text(errors="replace").splitlines():
            m = RE_TS.search(line)
            if not m:
                continue
            ts = time.mktime(time.strptime(m.group(1), "%Y-%m-%d %H:%M:%S"))
            for tag, rx in (("batch", RE_BATCH), ("mt", RE_MT), ("mt_done", RE_MT_DONE),
                            ("wt", RE_WT_START), ("wt_done", RE_WT_DONE), ("hb", RE_HB)):
                mm = rx.search(line)
                if mm:
                    events.append((ts, tag, mm.groups()))
                    break
    events.sort(key=lambda e: e[0])
    return events


def read_rep(path):
    try:
        return json.loads(Path(path).read_text())
    except Exception:
        return None


def progress_main(argv=None):
    ap = argparse.ArgumentParser(description="查看 tmol 建模进度")
    ap.add_argument("--out", required=True, help="输出目录，如 out/1BE9_out")
    ap.add_argument("--log", action="append", default=[], help="日志文件（可多次指定）")
    ap.add_argument("--width", type=int, default=28)
    args = ap.parse_args(argv)

    out = Path(args.out).resolve()
    tmol = out / "tmol"
    logs = args.log or [str(p) for p in (out.parent.parent / f"{out.name[:-4]}.log",
                                        out.parent.parent / f"{out.name[:-4]}_rerun.log") if p.exists()]
    events = parse_logs(logs)

    queue = []
    qfile = out / "predict" / "model_queue.csv"
    if qfile.exists():
        import csv
        with open(qfile, newline="") as fh:
            queue = list(csv.DictReader(fh))
    total_mut = len(queue)

    wt = read_rep(tmol / "wt" / "rep.json")
    wt_done = any(e[1] == "wt_done" for e in events)
    if wt is None and not wt_done:
        wt_line = "WT：未开始"
    elif wt is None:
        wt_line = "WT：已完成（无 rep.json）"
    else:
        wt_line = "WT：完成，代表 model %s，dG_bind %.2f REU" % (wt.get("rep_model"), wt.get("dg_bind", 0.0))

    cur_name, cur_done, cur_total, cur_batch = None, 0, 0, 0.0
    cur_start = None
    batch_size = 50
    hb_note = None
    last_ts = events[-1][0] if events else None
    done_list = []
    for ts, tag, g in events:
        if tag == "mt":
            cur_name, cur_total, cur_done, cur_start = g[0], int(g[2]), 0, ts
        elif tag == "batch":
            cur_done = int(g[0])
            cur_total = int(g[1])
            cur_batch = float(g[3])
            batch_size = int(g[2]) or batch_size
            last_ts = ts
        elif tag == "hb":
            last_ts = ts
            hb_note = "第 %s-%s 个仍在算（已 %s 分）" % (g[0], g[1], g[2])
        elif tag == "mt_done":
            done_list.append((g[0], float(g[2]), float(g[3]), float(g[4]), ts))
            cur_name, cur_done = None, 0
        elif tag == "wt":
            cur_name, cur_total, cur_done, cur_start = "WT", int(g[0]), 0, ts
        elif tag == "wt_done":
            cur_name, cur_done = None, 0

    if cur_name is None:
        hb_note = None

    print(wt_line)
    finished = sorted(glob.glob(str(tmol / "mt" / "*" / "rep.json")))
    if total_mut:
        print("突变体：%d / %d 完成" % (len(finished), total_mut))

    if cur_name and cur_total:
        frac = cur_done / cur_total
        bar = "#" * int(frac * args.width) + "." * (args.width - int(frac * args.width))
        elapsed = time.time() - cur_start if cur_start else 0.0
        eta = 0.0
        if cur_done and cur_batch:
            per_pose = cur_batch / float(batch_size)
            eta = per_pose * (cur_total - cur_done)
        if last_ts and time.time() - last_ts > 300:
            print("注意：最近 5 分钟没有新批次，进程可能已停止或被拖慢")
        tail = ("预计剩余 %.1f 分" % (eta / 60.0)) if cur_done else "剩余时间未知"
        print("当前：%s  [%s] %d/%d (%.0f%%)  已用 %.1f 分  %s"
              % (cur_name, bar, cur_done, cur_total, frac * 100, elapsed / 60.0, tail))
        if hb_note:
            print("  " + hb_note)
    elif not cur_name and total_mut and len(finished) >= total_mut:
        print("当前：全部突变体已完成")

    if done_list:
        print("最近完成：")
        for name, dg, ddg, secs, _ in done_list[-5:]:
            print("  %-6s dG_bind %8.2f  Δ %+6.2f  %5.0fs" % (name, dg, ddg, secs))
    if finished:
        print("产物总数：%d 个 rep.pdb" % len(finished))

# --------------------------------------------------------------------------
# dispatch
# --------------------------------------------------------------------------
COMMANDS = {
    "contacts": contacts_main,
    "rmsd": interface_rmsd_main,
    "plip": plip_delta_main,
    "fusion": score_fusion_main,
    "summary": summary_main,
    "plots": plots_main,
    "progress": progress_main,
}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__.strip())
        return 0 if argv else 2
    cmd, rest = argv[0], argv[1:]
    fn = COMMANDS.get(cmd)
    if fn is None:
        print("unknown command %r; choose from: %s" % (cmd, ", ".join(sorted(COMMANDS))), file=sys.stderr)
        return 2
    fn(rest)
    return 0


if __name__ == "__main__":
    sys.exit(main())