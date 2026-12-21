#!/usr/bin/env python3

import argparse
import os
import csv
import json
import statistics
import sys
import threading
import time
from pathlib import Path

AA3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
    "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
    "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
    "W": "TRP", "Y": "TYR",
}


def log(msg):
    print(f"[tmol {time.strftime('%F %T')}] {msg}", flush=True)


def die(msg):
    print(f"[tmol {time.strftime('%F %T')}] 错误: {msg}", file=sys.stderr, flush=True)
    sys.exit(1)


def parse_args():
    ap = argparse.ArgumentParser(description="tmol 建模")
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--queue", required=True, help="predict/model_queue.csv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--mutate-chain", required=True, help="突变链（逗号分隔可多链）")
    ap.add_argument("--rec-chains", required=True, help="受体链（逗号分隔可多链）")
    ap.add_argument("--nstruct", type=int, default=100)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--device", default="0")
    ap.add_argument("--num-repeats", type=int, default=2)
    ap.add_argument("--mt-start", choices=["wt-rep", "crystal", "ensemble"], default="wt-rep",
                    help="突变体 relax 起点：wt-rep=WT 代表构象（默认）；crystal=原始晶体结构")
    ap.add_argument("--batch", type=int, default=0, help="一次 relax 的构象数，0=全部")
    ap.add_argument("--pack", type=int, default=4, help="一次 relax 里同时采样的突变体数，0=全部待跑突变体")
    ap.add_argument("--dump-dir", default="", help="把每个结构（WT 与各突变体）的全原子系综存到该目录（npz + json）")
    ap.add_argument("--wt-only", action="store_true", help="只跑 WT 系综，队列可为空")
    ap.add_argument("--force", action="store_true")
    return ap.parse_args()


def mut_dir_name(row):
    """突变体目录名：优先用 name（如 N35W），缺失时用 wt+resi+mut 现拼。"""
    return row.get("name") or ("%s%s%s" % (row["wt"], row["resi"], row["mut"]))


def read_queue(path, allow_empty=False):
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            rows.append(row)
    if not rows and not allow_empty:
        die(f"建模队列为空: {path}")
    return rows


def read_pdb_residue_names(path):
    three_to_one = {v: k for k, v in AA3.items()}
    names = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            resn = line[17:20].strip().upper()
            chain = line[21].strip()
            try:
                resi = int(line[22:26])
            except ValueError:
                continue
            if resn in three_to_one:
                names.setdefault((chain, resi), three_to_one[resn])
    return names


def load_runtime(device_index):
    import torch
    from tmol import (
        beta2016_score_function,
        fast_relax,
        file_from_pose_stack,
        mutate_residue,
        pose_stack_from_file,
    )
    from tmol.pose import repeat_pose_stack, select_blocks
    from tmol.pose._pose_stack_builder import PoseStackBuilder

    dev = torch.device(f"cuda:{device_index}" if torch.cuda.is_available() else "cpu")
    return {
        "torch": torch,
        "dev": dev,
        "pose_stack_from_file": pose_stack_from_file,
        "beta2016_score_function": beta2016_score_function,
        "fast_relax": fast_relax,
        "file_from_pose_stack": file_from_pose_stack,
        "mutate_residue": mutate_residue,
        "repeat_pose_stack": repeat_pose_stack,
        "select_blocks": select_blocks,
        "pose_stack_builder": PoseStackBuilder.from_poses,
    }


def total_scores(rt, sfxn, pose):
    torch = rt["torch"]
    module = sfxn.render_whole_pose_scoring_module(pose)
    with torch.no_grad():
        raw = module(pose.coords)
    if raw.dim() > 1:
        raw = raw.reshape(raw.shape[0], -1).sum(dim=-1)
    return [float(x) for x in raw.reshape(-1)]


def _heartbeat(start_idx, end_idx, t0, stop):
    """单批算太久时每 2 分钟打一行，便于发现卡顿。"""
    while not stop.wait(120):
        log("  ...第 %d-%d 个仍在计算（已 %.1f 分）" % (start_idx, end_idx, (time.time() - t0) / 60.0))


def relax_ensemble(rt, sfxn, base_pose, nstruct, seed, batch, num_repeats, plan=None, dump=None):
    """批量 relax nstruct 次；批大小按配置直给，显存真不够时减半重试并记住。"""
    torch = rt["torch"]
    scores = []
    stacks = []
    done = 0
    step = nstruct if batch <= 0 else min(batch, nstruct)
    if plan and plan.get("cap"):
        step = min(step, int(plan["cap"]))
    waits = 0
    t_start = time.time()
    log("批大小 %d（nstruct %d，显存不足时自动减半）" % (step, nstruct))
    while done < nstruct:
        n = min(step, nstruct - done)
        torch.manual_seed(seed + done)
        t0 = time.time()
        stop_hb = threading.Event()
        threading.Thread(target=_heartbeat, args=(done + 1, done + n, t0, stop_hb), daemon=True).start()
        try:
            poses = base_pose.clone() if n == 1 else rt["repeat_pose_stack"](base_pose, n)
            relaxed = rt["fast_relax"](poses, sfxn, num_repeats=num_repeats)
            batch_scores = total_scores(rt, sfxn, relaxed)
        except RuntimeError as exc:
            if "out of memory" not in str(exc).lower():
                raise
            try:
                torch.cuda.empty_cache()
            except Exception:
                pass
            waits += 1
            if waits > 30:
                raise
            if plan is not None:
                plan["cap"] = max(1, n // 2)
            if n > 1:
                step = max(1, n // 2)
                log(f"显存不足（batch={n}），批大小降为 {step}")
            else:
                log("显存不足（batch=1），等待 60s 后重试")
                time.sleep(60)
            continue
        finally:
            stop_hb.set()
        scores.extend(batch_scores)
        stacks.append(relaxed)
        if dump is not None:
            dump.append(relaxed.coords.detach().cpu().numpy().astype("float32").reshape(relaxed.n_poses, -1, 3))
        done += n
        elapsed = time.time() - t_start
        eta = (elapsed / max(1, done)) * (nstruct - done)
        log("  relax %d/%d（%.0f%%）分数中位数 %.2f  本批 %d 个 %.1fs  已用 %.1f 分  剩余约 %.1f 分" % (done, nstruct, 100.0 * done / nstruct, statistics.median(scores), n, time.time() - t0, elapsed / 60.0, eta / 60.0))
    return scores, stacks, step


def relax_packed(rt, sfxn, starts, nstruct, seed, num_repeats):
    """把多个突变体的起点各复制 nstruct 份后拼成一个栈，一次 relax。"""
    torch = rt["torch"]
    tiled = []
    for st in starts:
        tiled.append(st.clone() if nstruct == 1 else rt["repeat_pose_stack"](st, nstruct))
    packed = tiled[0] if len(tiled) == 1 else rt["pose_stack_builder"](tiled, rt["dev"])
    log("一次 relax %d 个构象（%d 个结构 x %d）" % (packed.n_poses, len(starts), nstruct))
    torch.manual_seed(seed)
    t0 = time.time()
    stop_hb = threading.Event()
    threading.Thread(target=_heartbeat, args=(1, packed.n_poses, t0, stop_hb), daemon=True).start()
    try:
        relaxed = rt["fast_relax"](packed, sfxn, num_repeats=num_repeats)
        scores = total_scores(rt, sfxn, relaxed)
    finally:
        stop_hb.set()
    if len(scores) != packed.n_poses:
        die("relax 返回的构象数不符：%d != %d" % (len(scores), packed.n_poses))
    log("  合并 relax 完成：%d 个构象 %.1fs  分数中位数 %.2f" % (len(scores), time.time() - t0, statistics.median(scores)))
    return relaxed, scores, packed.n_poses


def pick_model(stacks, idx):
    """从分批结果里取出第 idx 个构象。"""
    for st in stacks:
        n = st.n_poses
        if idx < n:
            return st.split(idx)
        idx -= n
    raise IndexError("构象下标越界")


def dg_bind_ensemble(rt, sfxn, stacks, nstruct, rec_blocks, lig_blocks):
    """整系综每个构象的 dG_bind。"""
    vals = []
    for st in stacks:
        for i in range(st.n_poses):
            vals.extend(dg_bind_stack(rt, sfxn, st.split(i), rec_blocks, lig_blocks))
    return vals[:nstruct]


def relax_from_backbones(rt, sfxn, wt_stack, block, aa3, nstruct, seed, num_repeats, tag):
    torch = rt["torch"]
    n_wt = wt_stack.n_poses
    if nstruct > n_wt:
        mult = (nstruct + n_wt - 1) // n_wt
        stack = rt["repeat_pose_stack"](wt_stack, mult)
    else:
        stack = wt_stack
    for i in range(nstruct):
        stack = rt["mutate_residue"](stack, i, block, aa3, seed=seed + i)
    torch.manual_seed(seed)
    t0 = time.time()
    relaxed = rt["fast_relax"](stack, sfxn, num_repeats=num_repeats)
    scores = total_scores(rt, sfxn, relaxed)[:nstruct]
    log(f"  {tag} 系综分数中位数 {statistics.median(scores):.2f}（{time.time() - t0:.1f}s）")
    return scores, relaxed


def ensemble_coords(stacks, sample_stack=None):
    """把分块的 PoseStack 拼成 (n, atoms, 3) 数组，并去掉补齐的空原子槽。"""
    import numpy as np

    blocks = stacks if isinstance(stacks, list) else [stacks]
    arrs = []
    for c in blocks:
        if hasattr(c, "coords"):
            c = c.coords
        if hasattr(c, "detach"):
            c = c.detach().cpu().numpy()
        arrs.append(np.asarray(c, dtype="float32"))
    coords = np.concatenate(arrs, axis=0)
    if sample_stack is not None:
        real = sample_stack.real_atoms
        real = real.detach().cpu().numpy() if hasattr(real, "detach") else np.asarray(real)
        mask = real[0].astype(bool)
        if mask.shape[0] == coords.shape[1] and not mask.all():
            coords = coords[:, mask, :]
    return coords


def medoid_index(coords):
    """全原子 medoid：到系综内其他构象平均 RMSD 最小的构象（结构中心）。"""
    import numpy as np

    x = np.asarray(coords, dtype="float32")
    best, best_d = 0, None
    for i in range(x.shape[0]):
        d = x - x[i]
        m = float(np.sqrt((d * d).sum(axis=2).mean(axis=1)).mean())
        if best_d is None or m < best_d:
            best, best_d = i, m
    return best


def atom_table(pdb_path, coords0):
    """按 coords 的原子顺序返回原子名/残基名/链/位号。

    tmol 内部原子顺序与 PDB 写出顺序在个别残基内不同（如 HIS 的 HE1/HD2、ASN 的 O 位置），
    所以按坐标在残基内做一次最近匹配，把 PDB 的原子表对齐到 coords 的顺序。
    """
    import numpy as np

    name, resn, chain, resi, xyz = [], [], [], [], []
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("HETATM"):
                # 保留 pose 里的离子/配体（如 1JTG 的 Ca），但结晶水不进 pose
                if line[17:20].strip() in ("HOH", "WAT", "DOD"):
                    continue
            elif not line.startswith("ATOM"):
                continue
            name.append(line[12:16].strip())
            resn.append(line[17:20].strip())
            chain.append(line[21:22].strip())
            resi.append(int(line[22:26]))
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if not name:
        die("PDB 里没有原子: %s" % pdb_path)
    xyz = np.asarray(xyz, dtype="float64")
    coords0 = np.asarray(coords0, dtype="float64")
    out = {"name": [], "resn": [], "chain": [], "resi": []}
    n = len(name)
    i = k = 0
    while i < n:
        j = i
        while j < n and resi[j] == resi[i] and chain[j] == chain[i]:
            j += 1
        m = j - i
        if k + m > coords0.shape[0]:
            die("残基原子数超出系综：%s%d" % (chain[i], resi[i]))
        d = np.abs(xyz[i:j, None, :] - coords0[None, k:k + m, :]).max(axis=2)
        if float(d.min()) > 0.05:
            die("残基坐标对不上（最近 %.2f A）：%s%d" % (float(d.min()), chain[i], resi[i]))
        order = [None] * m
        used = set()
        for a in range(m):
            cost, b = min((d[a, b], b) for b in range(m) if b not in used)
            used.add(b)
            order[b] = i + a
        for b in range(m):
            src = order[b]
            for key in ("name", "resn", "chain", "resi"):
                out[key].append((name, resn, chain, resi)[("name", "resn", "chain", "resi").index(key)][src])
        i = j
        k += m
    if k != coords0.shape[0]:
        die("原子数不一致：coords %d vs PDB %d" % (coords0.shape[0], k))
    return out["name"], out["resn"], out["chain"], out["resi"]


def save_ensemble(rt, dump_dir, tag, chunks, scores, rep_idx, sample_stack, payload):
    """把一个结构的全原子系综存成 npz（coords + 原子表 + 分数）和同名 json。"""
    import numpy as np

    d = Path(dump_dir)
    d.mkdir(parents=True, exist_ok=True)
    coords = np.concatenate(chunks, axis=0)
    real = sample_stack.real_atoms
    real = real.detach().cpu().numpy() if hasattr(real, "detach") else np.asarray(real)
    mask = real[0].astype(bool)
    if mask.shape[0] == coords.shape[1] and not mask.all():
        coords = coords[:, mask, :]
    tmp = d / ("_atoms_%s.pdb" % tag)
    rt["file_from_pose_stack"](sample_stack.split(0), str(tmp))
    names, resn, chains, resi = atom_table(str(tmp), coords[0])
    tmp.unlink()
    np.savez_compressed(
        str(d / (tag + ".npz")),
        coords=coords,
        scores=np.asarray(scores, dtype="float64"),
        atom_name=np.asarray(names),
        res_name=np.asarray(resn),
        chain=np.asarray(chains),
        resseq=np.asarray(resi, dtype="int32"),
        rep_model=np.int32(rep_idx),
    )
    meta = dict(payload)
    meta.update({"tag": tag, "n_models": int(coords.shape[0]),
                 "n_atoms": int(coords.shape[1]), "rep_model": int(rep_idx)})
    (d / (tag + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    log("  系综已保存 %s（%d 个构象 x %d 原子）" % (d / (tag + ".npz"), coords.shape[0], coords.shape[1]))


def dg_bind(rt, sfxn, pose, rec_blocks, lig_blocks):
    e_all = total_scores(rt, sfxn, pose)[0]
    e_rec = total_scores(rt, sfxn, rt["select_blocks"](pose, rec_blocks))[0]
    e_lig = total_scores(rt, sfxn, rt["select_blocks"](pose, lig_blocks))[0]
    return e_all - e_rec - e_lig, e_all


def dg_bind_stack(rt, sfxn, pose, rec_blocks, lig_blocks):
    e_all = total_scores(rt, sfxn, pose)
    e_rec = total_scores(rt, sfxn, rt["select_blocks"](pose, rec_blocks))
    e_lig = total_scores(rt, sfxn, rt["select_blocks"](pose, lig_blocks))
    return [a - r - l for a, r, l in zip(e_all, e_rec, e_lig)]


def write_scores(path, scores, seeds, rep_idx):
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["model", "seed", "score", "is_rep"])
        for i, (score, seed) in enumerate(zip(scores, seeds)):
            writer.writerow([i, seed, f"{score:.3f}", int(i == rep_idx)])


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    (outdir / "wt").mkdir(parents=True, exist_ok=True)
    (outdir / "mt").mkdir(parents=True, exist_ok=True)
    mt_done = outdir / "mt" / "_done.json"

    rows = read_queue(args.queue, allow_empty=args.wt_only)
    seen = {}
    for row in rows:
        if row["name"] in seen:
            die("队列里 %s 重复（%s 与 %s）：突变名必须唯一" % (
                row["name"], seen[row["name"]], (row["chain"], row["resi"], row["mut"])))
        seen[row["name"]] = (row["chain"], row["resi"], row["mut"])

    names = read_pdb_residue_names(args.pdb)
    for row in rows:
        key = (row["chain"], int(row["resi"]))
        if key not in names:
            die(f"PDB 里找不到位点 {key}")
        if names[key] != row["wt"]:
            die(f"位点 {key} 的 WT 与队列不一致：PDB={names[key]} 队列={row['wt']}")

    todo = []
    for row in rows:
        rep = outdir / "mt" / mut_dir_name(row) / "rep.pdb"
        if rep.exists() and not args.force:
            continue
        todo.append(row)
    wt_stack = None
    wt_rep = outdir / "wt" / "rep.pdb"
    need_wt = args.force or not wt_rep.exists()
    if not todo and not need_wt:
        log(f"全部产物已存在（{len(rows)} 个突变体），跳过")
        return 0

    device_index = int(args.device)
    if device_index > 0:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(device_index)
        log(f"将物理 GPU{device_index} 重映射为 cuda:0（tmol 仅支持 ordinal 0）")
        device_index = 0
    rt = load_runtime(device_index)
    sfxn = rt["beta2016_score_function"](rt["dev"])
    log(f"载入 {args.pdb}（device={rt['dev']}）")
    pose = rt["pose_stack_from_file"](args.pdb, rt["dev"])

    info = pose.pdb_info
    chain_labels = list(info.chain_labels[0])
    residue_labels = [int(x) for x in info.residue_labels[0]]
    block_of = {}
    for idx, (chain, resi) in enumerate(zip(chain_labels, residue_labels)):
        block_of[(chain, resi)] = idx
    rec_blocks = [i for i, c in enumerate(chain_labels) if c in set(args.rec_chains.split(","))]
    lig_blocks = [i for i, c in enumerate(chain_labels) if c in set(args.mutate_chain.split(","))]
    if not rec_blocks or not lig_blocks:
        die(f"链划分失败：受体 {args.rec_chains} 配体 {args.mutate_chain}，PDB 链 {sorted(set(chain_labels))}")
    log(f"受体 {len(rec_blocks)} 残基 / 突变链 {len(lig_blocks)} 残基")

    settings = {
        "pdb": args.pdb,
        "nstruct": args.nstruct,
        "seed": args.seed,
        "num_repeats": args.num_repeats,
        "batch": args.batch,
        "mutate_chain": args.mutate_chain,
        "rec_chains": args.rec_chains,
        "mt_start": args.mt_start,
    }

    plan = {}
    dump_dir = Path(args.dump_dir) if args.dump_dir else None
    if dump_dir is not None:
        log(f"系综保留：全原子坐标写入 {dump_dir}")

    # ---- WT ----
    wt_scores_path = outdir / "wt" / "scores.csv"
    wt_json_path = outdir / "wt" / "rep.json"
    if need_wt:
        log(f"WT 系综：relax ×{args.nstruct}")
        t0 = time.time()
        dump_chunks = [] if dump_dir is not None else None
        scores, stacks, step = relax_ensemble(rt, sfxn, pose, args.nstruct, args.seed, args.batch,
                                               args.num_repeats, plan, dump_chunks)
        wt_stack = stacks[0] if len(stacks) == 1 else None
        rep_idx = medoid_index(ensemble_coords(stacks, pose))
        log(f"WT 代表构象：model {rep_idx}（全原子 medoid，共 {len(scores)} 个）")
        seeds = [args.seed + i for i in range(len(scores))]
        write_scores(wt_scores_path, scores, seeds, rep_idx)
        rep_stack = pick_model(stacks, rep_idx)
        rt["file_from_pose_stack"](rep_stack, str(wt_rep))
        dg, total = dg_bind(rt, sfxn, rep_stack, rec_blocks, lig_blocks)
        wt_dg_list = dg_bind_ensemble(rt, sfxn, stacks, args.nstruct, rec_blocks, lig_blocks)
        payload = {
            **settings,
            "role": "WT",
            "n_models": len(scores),
            "batch_used": step,
            "score_median": statistics.median(scores),
            "score_best": min(scores),
            "rep_model": rep_idx,
            "rep_score": scores[rep_idx],
            "rep_total_score": total,
            "dg_bind": dg,
            "dg_bind_ens": statistics.median(wt_dg_list),
            "dg_bind_ens_sd": statistics.stdev(wt_dg_list) if len(wt_dg_list) > 1 else 0.0,
            "seconds": time.time() - t0,
        }
        wt_json_path.write_text(json.dumps(payload, indent=2) + "\n")
        if dump_dir is not None and dump_chunks is not None:
            save_ensemble(rt, dump_dir, "wt", dump_chunks, scores, rep_idx, stacks[0], payload)
        log(f"WT 代表构象 model {rep_idx}（分数 {scores[rep_idx]:.2f}），dG_bind {dg:.2f} REU，{time.time() - t0:.0f}s")
    else:
        log("WT 产物已存在，跳过 WT 系综（--force 可重跑）")
        rep_stack = rt["pose_stack_from_file"](str(wt_rep), rt["dev"])
        payload = json.loads(wt_json_path.read_text())

    # ---- MT ----
    results = []
    pending = []
    for row in rows:
        mut_name = mut_dir_name(row)
        mt_dir = outdir / "mt" / mut_name
        mt_dir.mkdir(parents=True, exist_ok=True)
        rep_path = mt_dir / "rep.pdb"
        json_path = mt_dir / "rep.json"
        if rep_path.exists() and json_path.exists() and not args.force:
            log(f"{mut_name} 已存在，跳过")
            results.append(json.loads(json_path.read_text()))
            continue
        if row not in todo:
            results.append(json.loads(json_path.read_text()))
            continue
        pending.append(row)

    def finish_mutant(row, scores, rep_idx, mt_rep, mt_dg_list, coords_chunk, sample_stack, step, t0):
        mut_name = mut_dir_name(row)
        mt_dir = outdir / "mt" / mut_name
        seeds = [args.seed + i for i in range(len(scores))]
        write_scores(mt_dir / "scores.csv", scores, seeds, rep_idx)
        rt["file_from_pose_stack"](mt_rep, str(mt_dir / "rep.pdb"))
        dg, total = dg_bind(rt, sfxn, mt_rep, rec_blocks, lig_blocks)
        dg_ens = statistics.median(mt_dg_list)
        wt_dg_ens = payload.get("dg_bind_ens", payload["dg_bind"])
        entry = {
            **settings,
            "role": "MT",
            "name": mut_name,
            "chain": row["chain"],
            "resi": int(row["resi"]),
            "wt": row["wt"],
            "mut": row["mut"],
            "n_models": len(scores),
            "batch_used": step,
            "score_median": statistics.median(scores),
            "score_best": min(scores),
            "rep_model": rep_idx,
            "rep_score": scores[rep_idx],
            "rep_total_score": total,
            "dg_bind": dg,
            "dg_bind_ens": dg_ens,
            "dg_bind_ens_sd": statistics.stdev(mt_dg_list) if len(mt_dg_list) > 1 else 0.0,
            "n_dg": len(mt_dg_list),
            "ddg_bind_tmol": dg_ens - wt_dg_ens,
            "ddg_bind_rep": dg - payload["dg_bind"],
            "ddg_total_tmol": total - payload["rep_total_score"],
            "binding_ddg_pred": float(row["binding_ddg"]) if row.get("binding_ddg") else None,
            "stability_ddg_pred": float(row["stability_ddg"]) if row.get("stability_ddg") else None,
            "seconds": time.time() - t0,
        }
        (mt_dir / "rep.json").write_text(json.dumps(entry, indent=2) + "\n")
        if dump_dir is not None and coords_chunk is not None:
            save_ensemble(rt, dump_dir, mut_name, coords_chunk, scores, rep_idx, sample_stack, entry)
        results.append(entry)
        log(f"{mut_name} 完成：代表构象 model {rep_idx}，dG_bind {dg:.2f}（Δ {entry['ddg_bind_tmol']:+.2f}），{time.time() - t0:.0f}s")
        return entry

    pack = args.pack if args.pack > 0 else max(1, len(pending))
    pack_full = pack
    retry_in = 0
    skipped = []
    log("待建模 %d 个突变体，同时采样 %d 个（--pack %d，显存不足自动减半）" % (len(pending), min(pack, max(1, len(pending))), args.pack))
    idx = 0
    while idx < len(pending):
        size = min(pack, len(pending) - idx)
        chunk = pending[idx:idx + size]
        advance = size
        t0 = time.time()
        if args.mt_start == "ensemble":
            chunk = chunk[:1]
            advance = 1
            row = chunk[0]
            if wt_stack is None:
                die("--mt-start ensemble 需要 WT 全系综：请用新的 outdir 或 --force 重跑")
            block = block_of[(row["chain"], int(row["resi"]))]
            log(f"{mut_dir_name(row)}（{row['chain']}{row['resi']} {row['wt']}->{row['mut']}）沿 WT 系综骨架 relax ×{args.nstruct}")
            scores_all, relaxed = relax_from_backbones(rt, sfxn, wt_stack, block, AA3[row["mut"]],
                                                       args.nstruct, args.seed, args.num_repeats, mut_dir_name(row))
            step = 1
        else:
            start_stack = pose if args.mt_start == "crystal" else rep_stack
            starts = []
            kept = []
            for row in chunk:
                name = mut_dir_name(row)
                log(f"{name}（{row['chain']}{row['resi']} {row['wt']}->{row['mut']}）突变 + relax ×{args.nstruct}")
                block = block_of[(row["chain"], int(row["resi"]))]
                try:
                    starts.append(rt["mutate_residue"](start_stack, 0, block, AA3[row["mut"]], seed=args.seed))
                except ValueError as exc:
                    reason = (str(exc).splitlines() or [exc.__class__.__name__])[0]
                    skipped.append({"name": name, "chain": row["chain"], "resi": row["resi"],
                                    "wt": row["wt"], "mut": row["mut"], "reason": reason})
                    log(f"  跳过 {name}：tmol 无法在该位点建模（{reason}）")
                    continue
                kept.append(row)
            chunk = kept
            if not chunk:
                idx += advance
                continue
            try:
                relaxed, scores_all, step = relax_packed(rt, sfxn, starts, args.nstruct, args.seed, args.num_repeats)
            except RuntimeError as exc:
                try:
                    rt["torch"].cuda.empty_cache()
                except Exception:
                    pass
                if "out of memory" not in str(exc).lower() or len(chunk) == 1:
                    raise
                pack = max(1, len(chunk) // 2)
                retry_in = 3
                log(f"显存不足：同时采样的突变体降为 {pack} 个后重试（{retry_in} 批后恢复 {pack_full}）")
                continue
        n = args.nstruct
        for j, row in enumerate(chunk):
            off = j * n
            scores = scores_all[off:off + n]
            ens_coords = relaxed.coords[off:off + n]
            rep_idx = medoid_index(ensemble_coords(ens_coords, relaxed.split(off)))
            mt_rep = relaxed.split(off + rep_idx)
            mt_dg_list = []
            for k in range(n):
                mt_dg_list.extend(dg_bind_stack(rt, sfxn, relaxed.split(off + k), rec_blocks, lig_blocks))
            coords_chunk = None
            if dump_dir is not None:
                coords_chunk = [relaxed.coords[off:off + n].detach().cpu().numpy().astype("float32").reshape(n, -1, 3)]
            finish_mutant(row, scores, rep_idx, mt_rep, mt_dg_list, coords_chunk, relaxed.split(off), step, t0)
        del relaxed
        try:
            rt["torch"].cuda.empty_cache()
        except Exception:
            pass
        idx += advance
        if pack < pack_full:
            retry_in -= 1
            if retry_in <= 0:
                log("恢复同时采样 %d 个突变体（--pack %d）" % (pack_full, args.pack))
                pack = pack_full

    # ---- 汇总 ----
    table = outdir / "dg_bind.csv"
    cols = ["name", "chain", "resi", "wt", "mut", "dg_bind", "dg_bind_ens", "ddg_bind_tmol",
            "ddg_bind_rep", "rep_score",
            "ddg_total_tmol", "binding_ddg_pred", "stability_ddg_pred", "n_models", "batch_used", "seconds"]
    with open(table, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerow({"name": "WT", "dg_bind": f"{payload['dg_bind']:.3f}",
                         "rep_score": f"{payload['rep_score']:.3f}", "n_models": payload["n_models"],
                         "batch_used": payload.get("batch_used", args.batch), "seconds": f"{payload['seconds']:.1f}"})
        for entry in results:
            row = dict(entry)
            for key in ("dg_bind", "ddg_bind_tmol", "rep_score", "ddg_total_tmol"):
                if row.get(key) is not None:
                    row[key] = f"{row[key]:.3f}"
            writer.writerow(row)

    mt_done.write_text(json.dumps({"settings": settings, "n_mutations": len(results),
                                   "finished": time.strftime("%F %T")}, indent=2) + "\n")
    if skipped:
        skip_table = outdir / "skipped.csv"
        with open(skip_table, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=["name", "chain", "resi", "wt", "mut", "reason"])
            writer.writeheader()
            writer.writerows(skipped)
        log(f"跳过 {len(skipped)} 个突变体（tmol 无法建模）：{skip_table}")
    log(f"完成：{table}（{len(results)} 个突变体）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
