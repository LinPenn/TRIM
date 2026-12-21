#!/usr/bin/env python3

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

# --------------------------------------------------------------------------
# base
# --------------------------------------------------------------------------
AA20 = "ACDEFGHIKLMNPQRSTVWY"
LONG_FIELDS = ("chain", "resi", "wt", "mut", "ddg")


def die(msg):
    sys.stderr.write("[predict] %s\n" % msg)
    sys.exit(1)


def log(msg):
    sys.stderr.write("[predict] %s\n" % msg)
    sys.stderr.flush()


def read_sites(path):
    """位点表 -> [{'chain','resi','wt'}]，保序。"""
    if not os.path.isfile(path):
        die("找不到位点表 %s" % path)
    rows = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        missing = {"chain", "resi", "wt"} - set(reader.fieldnames or ())
        if missing:
            die("%s 缺少列 %s" % (path, ",".join(sorted(missing))))
        for row in reader:
            try:
                resi = int(row["resi"])
            except (TypeError, ValueError):
                die("%s 里位号 %r 不是整数" % (path, row.get("resi")))
            wt = (row.get("wt") or "").strip().upper()
            if wt not in AA20:
                die("%s 里 %s%d 的野生态 %r 不是标准氨基酸" % (path, row["chain"], resi, wt))
            rows.append({"chain": row["chain"].strip(), "resi": resi, "wt": wt})
    if not rows:
        die("位点表 %s 为空" % path)
    chains = {r["chain"] for r in rows}
    if len(chains) != 1:
        die("位点表跨了多条链 %s：适配器按单链设计" % sorted(chains))
    return rows


def site_key(site):
    return (site["chain"], int(site["resi"]))

def write_long(path, records):
    """records: 可迭代的 (chain, resi, wt, mut, ddg)。"""
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    n = 0
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(LONG_FIELDS)
        for chain, resi, wt, mut, ddg in records:
            writer.writerow([chain, int(resi), wt, mut, "%.4f" % float(ddg)])
            n += 1
    log("写出 %s（%d 行）" % (path, n))

def read_long(path):
    if not os.path.isfile(path):
        die("找不到预测结果 %s" % path)
    rows = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        missing = set(LONG_FIELDS) - set(reader.fieldnames or ())
        if missing:
            die("%s 缺少列 %s" % (path, ",".join(sorted(missing))))
        for row in reader:
            rows.append({
                "chain": row["chain"].strip(),
                "resi": int(row["resi"]),
                "wt": row["wt"].strip(),
                "mut": row["mut"].strip(),
                "ddg": float(row["ddg"]),
            })
    return rows

def validate(rows, sites, label):
    by_key = {}
    for row in rows:
        key = (row["chain"], row["resi"])
        if not math.isfinite(row["ddg"]):
            die("%s: %s%d%s 的 ddg 不是有限数（%r）" % (
                label, row["wt"], row["resi"], row["mut"], row["ddg"]))
        by_key.setdefault(key, {})[row["mut"]] = row

    wanted = {site_key(s) for s in sites}
    extra = sorted(set(by_key) - wanted)
    if extra:
        die("%s: 结果里出现了位点表之外的 %d 个位点，例如 %s" % (label, len(extra), extra[:5]))

    problems = []
    for site in sites:
        key = site_key(site)
        got = by_key.get(key)
        if not got:
            problems.append("%s%d 没有结果" % (site["chain"], site["resi"]))
            continue
        want_muts = set(AA20) - {site["wt"]}
        if set(got) != want_muts:
            missing = want_muts - set(got)
            strange = set(got) - want_muts
            problems.append("%s%d: 缺 %s / 多 %s" % (
                site["chain"], site["resi"], sorted(missing), sorted(strange)))
            continue
        for mut, row in got.items():
            if row["wt"] != site["wt"]:
                problems.append("%s%d%s: 结果里野生态是 %s，位点表是 %s" % (
                    site["chain"], site["resi"], mut, row["wt"], site["wt"]))
    if problems:
        die("%s 校验失败（前 5 条，共 %d 条）：%s" % (label, len(problems), "; ".join(problems[:5])))
    log("%s 校验通过：%d 个位点 x 19 = %d 行" % (label, len(sites), len(rows)))


def write_meta(path, **fields):
    meta = dict(fields)
    meta.setdefault("units", "kcal/mol")
    meta.setdefault("sign", "positive_is_unfavorable")
    meta.setdefault("timestamp", time.strftime("%Y-%m-%dT%H:%M:%S"))
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(meta, fh, indent=2, sort_keys=True)
        fh.write("\n")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

# --------------------------------------------------------------------------
# registry
# --------------------------------------------------------------------------
PREDICTORS = {
    # name: kind（binding / stability / both）、conda 环境
    "pythia": {"kind": "binding", "env": "pythia-ppi"},
    "spurs": {"kind": "stability", "env": "SPURS"},
    "dummy": {"kind": "both", "env": None},
}

def get(name):
    try:
        return dict(PREDICTORS[name], name=name)
    except KeyError:
        raise SystemExit("未知预测器 %r；已注册：%s" % (name, ", ".join(sorted(PREDICTORS))))


def names_for(kind):
    return sorted(n for n, spec in PREDICTORS.items() if spec["kind"] in (kind, "both"))

# --------------------------------------------------------------------------
# combine
# --------------------------------------------------------------------------
#!/usr/bin/env python3

def load(path, sites, label):
    rows = read_long(path)
    validate(rows, sites, label)
    table = {}
    for row in rows:
        table[(row["chain"], row["resi"], row["mut"])] = row["ddg"]
    return table

def combine_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--binding", required=True)
    ap.add_argument("--stability", required=True)
    ap.add_argument("--stab-max", type=float, default=0.5)
    ap.add_argument("--top-k", type=int, default=0, help="0 = 全部进建模队列")
    ap.add_argument("--out", required=True, help="selected_mutations.csv（全部通过过滤的）")
    ap.add_argument("--queue", required=True, help="model_queue.csv（topK 实际建模的）")
    ap.add_argument("--stats", help="统计 JSON")
    args = ap.parse_args(argv)

    sites = read_sites(args.sites)
    binding = load(args.binding, sites, "binding(%s)" % os.path.basename(args.binding))
    stability = load(args.stability, sites, "stability(%s)" % os.path.basename(args.stability))

    rows = []
    for site in sites:
        for mut in AA20:
            if mut == site["wt"]:
                continue
            key = (site["chain"], site["resi"], mut)
            if key not in binding or key not in stability:
                die("%s%d%s 在预测结果里缺失" % (site["chain"], site["resi"], mut))
            rows.append({
                "chain": site["chain"], "resi": site["resi"], "wt": site["wt"], "mut": mut,
                "binding": binding[key], "stability": stability[key],
            })

    total = len(rows)
    kept = [r for r in rows if r["stability"] <= args.stab_max]
    dropped = total - len(kept)
    if not kept:
        die("stability <= %.2f 的突变一个都不剩（总 %d 个）：阈值太严" % (args.stab_max, total))
    kept.sort(key=lambda r: (-r["binding"], r["chain"], r["resi"], r["mut"]))
    for i, row in enumerate(kept, 1):
        row["rank"] = i
        row["name"] = "%s%d%s" % (row["wt"], row["resi"], row["mut"])

    fields = ["rank", "name", "chain", "resi", "wt", "mut", "binding_ddg", "stability_ddg"]

    def dump(path, subset):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(fields)
            for r in subset:
                writer.writerow([r["rank"], r["name"], r["chain"], r["resi"], r["wt"], r["mut"],
                                 "%.4f" % r["binding"], "%.4f" % r["stability"]])

    dump(args.out, kept)
    k = args.top_k if args.top_k > 0 else len(kept)
    queue = kept[:k]
    dump(args.queue, queue)

    stats = {"mutations_total": total, "passed_stability": len(kept), "dropped_stability": dropped,
             "pass_rate": round(len(kept) / total, 4), "stab_max": args.stab_max,
             "top_k": args.top_k, "queued": len(queue),
             "binding_positive": sum(1 for r in kept if r["binding"] > 0)}
    if args.stats:
        os.makedirs(os.path.dirname(os.path.abspath(args.stats)), exist_ok=True)
        with open(args.stats, "w") as fh:
            json.dump(stats, fh, indent=2, sort_keys=True)
            fh.write("\n")
    log("突变 %d 个：stability <= %.2f 留下 %d（%.1f%%），进建模队列 %d 个" % (
        total, args.stab_max, len(kept), 100.0 * len(kept) / total, len(queue)))
    return 0

# --------------------------------------------------------------------------
# dummy
# --------------------------------------------------------------------------
#!/usr/bin/env python3

def dummy_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--mutate-chain", help="兼容统一 CLI")
    ap.add_argument("--rec-chains", help="兼容统一 CLI")
    args = ap.parse_args(argv)

    sites = read_sites(args.sites)
    records = []
    for site in sites:
        for k, mut in enumerate(AA20):
            if mut == site["wt"]:
                continue
            ddg = 1.2 * math.sin(7.0 * site["resi"] + 2.3 * k) + 0.5 * math.cos(3.0 * site["resi"])
            records.append((site["chain"], site["resi"], site["wt"], mut, ddg))
    write_long(args.out, records)
    write_meta(args.meta, predictor="dummy", kind="both", model="analytic",
                    n_sites=len(sites), n_rows=len(records),
                    pdb=os.path.abspath(args.pdb), pdb_sha256=sha256(args.pdb))
    return 0

# --------------------------------------------------------------------------
# pythia
# --------------------------------------------------------------------------
#!/usr/bin/env python3

def _device_env(device):
    """Pythia 内部有模块固定在 cuda:0，用 CUDA_VISIBLE_DEVICES 把物理卡重映射成 cuda:0。"""
    dev = (device or "cuda:0").strip()
    idx = dev.split(":", 1)[1] if ":" in dev else dev
    if idx in ("", "0"):
        return dev, None
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = idx
    log("物理 GPU%s 重映射为 cuda:0（Pythia 内部固定 cuda:0）" % idx)
    return "cuda:0", env

def pythia_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--pythia-dir", default=os.environ.get("TRIM_PYTHIA_DIR") or os.path.expanduser("~/software/pythia_ppi"))
    ap.add_argument("--model-name", default=os.environ.get("TRIM_PYTHIA_MODEL") or "ppi_affinity")
    ap.add_argument("--device", default="cuda:" + (os.environ.get("TRIM_DEVICE") or "0"))
    ap.add_argument("--mutate-chain", help="兼容统一 CLI；实际以位点表的链为准")
    ap.add_argument("--rec-chains", help="兼容统一 CLI；Pythia 用整复合物")
    args = ap.parse_args(argv)

    sites = read_sites(args.sites)
    chain = sites[0]["chain"]
    if args.mutate_chain and args.mutate_chain.strip().upper() != chain:
        die("--mutate-chain %s 与位点表链 %s 不一致" % (args.mutate_chain, chain))
    wanted = {(s["chain"], s["resi"]): s["wt"] for s in sites}

    work = tempfile.mkdtemp(prefix="trim_pythia_")
    pdb_dir = os.path.join(work, "pdb")
    out_dir = os.path.join(work, "out")
    os.makedirs(pdb_dir)
    shutil.copyfile(args.pdb, os.path.join(pdb_dir, os.path.basename(args.pdb)))
    device, extra_env = _device_env(args.device)
    cmd = [sys.executable, "run_batch.py", "--pdb_dir", pdb_dir, "--out_dir", out_dir,
           "--device", device, "--model_name", args.model_name]
    log("Pythia-PPI: %s (cwd=%s)" % (" ".join(cmd), args.pythia_dir))
    subprocess.run(cmd, cwd=args.pythia_dir, check=True, env=extra_env)

    stem = os.path.basename(args.pdb)
    if stem.lower().endswith(".pdb"):
        stem = stem[:-4]
    csv_path = os.path.join(out_dir, stem + ".csv")
    if not os.path.isfile(csv_path):
        die("Pythia-PPI 没有写出 %s（目录内容：%s）" % (csv_path, sorted(os.listdir(out_dir))))

    got = {}
    with open(csv_path, newline="") as fh:
        for row in csv.DictReader(fh):
            key = (row["chain"].strip(), int(row["res_position"]))
            if key not in wanted:
                continue
            got.setdefault(key, {})[row["mut"].strip()] = (row["wt"].strip(), float(row["raw"]))
    if not got:
        die("Pythia-PPI 结果里没有界面位点（链 %s）" % chain)

    records = []
    for site in sites:
        key = (site["chain"], site["resi"])
        vals = got.get(key)
        if not vals:
            die("Pythia-PPI 缺少界面位点 %s%d" % (site["chain"], site["resi"]))
        for mut, (wt, ddg) in sorted(vals.items()):
            if wt != site["wt"]:
                die("Pythia-PPI 在 %s%d 上读到 wt=%s，位点表是 %s" % (
                    site["chain"], site["resi"], wt, site["wt"]))
            if mut == site["wt"]:
                continue
            records.append((site["chain"], site["resi"], site["wt"], mut, ddg))

    write_long(args.out, records)
    write_meta(args.meta, predictor="pythia", kind="binding", model=args.model_name,
                    env=os.environ.get("CONDA_DEFAULT_ENV", ""), device=args.device,
                    pdb=os.path.abspath(args.pdb), pdb_sha256=sha256(args.pdb),
                    n_sites=len(sites), n_rows=len(records))
    return 0

# --------------------------------------------------------------------------
# spurs
# --------------------------------------------------------------------------
#!/usr/bin/env python3

STD3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

def chain_entries(pdb_path, chain):
    """链内残基 -> [(原 resi, aa1)]，顺序即模型数组顺序。"""
    from Bio.PDB import PDBParser

    model = next(iter(PDBParser(QUIET=True).get_structure("trim", pdb_path)))
    if chain not in model:
        die("PDB %s 里没有链 %s" % (pdb_path, chain))
    entries = []
    for res in model[chain]:
        if res.id[0] != " ":
            continue
        tag = "%s%d" % (res.resname, res.id[1])
        if res.id[2] != " ":
            die("残基 %s 带插入码 %r：位号会与相邻残基合并，拒绝继续" % (tag, res.id[2]))
        for atom in ("N", "CA", "C", "O"):
            if atom not in res:
                die("残基 %s 缺少主链原子 %s：位号无法与 PDB 一一对应" % (tag, atom))
        entries.append((res.id[1], STD3_TO_1.get(res.resname.upper())))
    if not entries:
        die("链 %s 上没有可用残基" % chain)
    nums = [r for r, _ in entries]
    if len(set(nums)) != len(nums):
        die("链 %s 上有重复残基编号" % chain)
    return entries

def prepare_chain_pdb(pdb_path, chain):
    """编号有空洞时生成连续编号副本"""
    entries = chain_entries(pdb_path, chain)
    nums = [r for r, _ in entries]
    span = max(nums) - min(nums) + 1
    if span == len(entries):
        return pdb_path, entries
    newno = {resi: min(nums) + i for i, (resi, _) in enumerate(entries)}
    fd, path = tempfile.mkstemp(prefix="trim_chain_", suffix=".pdb")
    os.close(fd)
    with open(pdb_path) as fh, open(path, "w") as out:
        for line in fh:
            if (line.startswith(("ATOM  ", "HETATM")) and len(line) > 26
                    and line[21] == chain and line[26] == " "
                    and line[17:20].strip() in STD3_TO_1):
                key = int(line[22:26])
                if key in newno:
                    line = line[:22] + "%4d" % newno[key] + line[26:]
            out.write(line)
    log("链 %s 有 %d 个编号空洞：生成连续编号副本 %s" % (chain, span - len(entries), path))
    return path, entries

def verify_seq(seq, entries, label):
    if len(seq) != len(entries):
        die("%s 序列长度 %d 与 PDB 残基数 %d 不一致" % (label, len(seq), len(entries)))
    bad = []
    for i, (ch, (resi, aa1)) in enumerate(zip(seq, entries)):
        if aa1 is None:
            bad.append("index=%d PDB 残基 %d 不是标准氨基酸" % (i, resi))
        elif ch != aa1:
            bad.append("index=%d 模型 wt=%s / PDB %s%d" % (i, ch, aa1, resi))
    if bad:
        die("%s 位号核对失败（前 5 条，共 %d 条）：%s" % (label, len(bad), "; ".join(bad[:5])))
    log("%s 位号核对通过：%d 个残基" % (label, len(entries)))

def spurs_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--spurs-dir", default=os.environ.get("TRIM_SPURS_DIR") or os.path.expanduser("~/software/SPURS"))
    ap.add_argument("--mutate-chain", help="兼容统一 CLI；实际以位点表的链为准")
    ap.add_argument("--rec-chains", help="兼容统一 CLI；SPURS 只用单链")
    args = ap.parse_args(argv)

    sites = read_sites(args.sites)
    chain = sites[0]["chain"]
    if args.mutate_chain and args.mutate_chain.strip().upper() != chain:
        die("--mutate-chain %s 与位点表链 %s 不一致" % (args.mutate_chain, chain))

    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    dev_idx = (os.environ.get("TRIM_DEVICE") or "0").strip()
    if ":" in dev_idx:
        dev_idx = dev_idx.split(":", 1)[1]
    if dev_idx not in ("", "0"):
        os.environ["CUDA_VISIBLE_DEVICES"] = dev_idx
        log("物理 GPU%s 重映射为 cuda:0（SPURS 默认用 cuda:0）" % dev_idx)
    sys.path.insert(0, args.spurs_dir)
    import torch
    from spurs.inference import get_SPURS, get_SPURS_from_hub, parse_pdb

    ckpt_dir = os.environ.get("TRIM_SPURS_CKPT") or os.path.expanduser("~/software/SPURS/weights")
    if os.path.isfile(os.path.join(ckpt_dir, "checkpoints", "best.ckpt")) and os.path.isfile(os.path.join(ckpt_dir, ".hydra", "config.yaml")):
        log("SPURS 权重取自本地目录 %s" % ckpt_dir)
        model, cfg = get_SPURS(ckpt_dir)
    else:
        log("SPURS 权重取自 HuggingFace 缓存")
        model, cfg = get_SPURS_from_hub()
    model.eval()
    use_pdb, entries = prepare_chain_pdb(args.pdb, chain)
    name = os.path.basename(args.pdb).rsplit(".pdb", 1)[0]
    parsed = parse_pdb(use_pdb, name, chain, cfg)
    seq = str(parsed["seq"])
    verify_seq(seq, entries, "SPURS")

    with torch.no_grad():
        ddg = model(parsed, return_logist=True)
    mat = ddg.float().cpu().tolist()
    if len(mat) != len(seq):
        die("SPURS 输出 %d 行，与序列长度 %d 不一致" % (len(mat), len(seq)))

    row_of = {resi: i for i, (resi, _) in enumerate(entries)}
    records = []
    for site in sites:
        i = row_of.get(site["resi"])
        if i is None:
            die("SPURS 的残基表里没有 %s%d" % (site["chain"], site["resi"]))
        if seq[i] != site["wt"]:
            die("SPURS 在 %s%d 上读到 %s，位点表是 %s" % (
                site["chain"], site["resi"], seq[i], site["wt"]))
        for k, mut in enumerate(AA20):
            if mut == site["wt"]:
                continue
            records.append((site["chain"], site["resi"], site["wt"], mut, mat[i][k]))

    write_long(args.out, records)
    write_meta(args.meta, predictor="spurs", kind="stability",
                    model="SPURS (get_SPURS_from_hub)", env=os.environ.get("CONDA_DEFAULT_ENV", ""),
                    pdb=os.path.abspath(args.pdb), pdb_sha256=sha256(args.pdb),
                    n_sites=len(sites), n_rows=len(records))
    return 0

# ---------------------------------------------------------------------------
# check 
# ---------------------------------------------------------------------------
def check_main(argv=None):
    ap = argparse.ArgumentParser(prog='predictors.py check', description='validate adapter output')
    ap.add_argument('--check', required=True, help='long table CSV')
    ap.add_argument('--sites', required=True)
    ap.add_argument('--label', default='adapter')
    a = ap.parse_args(argv)
    validate(read_long(a.check), read_sites(a.sites), a.label)
    return 0

# ---------------------------------------------------------------------------
# dispatch
# ---------------------------------------------------------------------------
USAGE = ('usage: predictors.py <command> [options]' + chr(10) + chr(10) +
         '  spec <name>     print kind<TAB>env' + chr(10) +
         '  list            list registered predictors' + chr(10) +
         '  check           validate an adapter long-table output' + chr(10) +
         '  combine         filter by stability, rank by binding, take top-K' + chr(10) +
         '  pythia | spurs | dummy   run one adapter')

COMMANDS = {'check': check_main, 'combine': combine_main,
            'pythia': pythia_main, 'spurs': spurs_main, 'dummy': dummy_main}

def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ('-h', '--help'):
        print(USAGE)
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd == 'spec':
        if not rest:
            print('usage: predictors.py spec <name>', file=sys.stderr)
            return 2
        spec = get(rest[0])
        print('%s\t%s' % (spec['kind'], spec['env'] or '-'))
        return 0
    if cmd == 'list':
        for n in sorted(PREDICTORS):
            print(n, PREDICTORS[n]['kind'], PREDICTORS[n]['env'] or '-')
        return 0
    fn = COMMANDS.get(cmd)
    if fn is None:
        print('unknown command: %s' % cmd, file=sys.stderr)
        print(USAGE, file=sys.stderr)
        return 2
    r = fn(rest)
    return 0 if r is None else r

if __name__ == '__main__':
    sys.exit(main())