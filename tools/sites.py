#!/usr/bin/env python3
"""界面位点：几何壳层内的突变链残基（默认 8 A）"""
import argparse
import csv
import os
import sys

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "C", "PYL": "K",
}

SS_CUTOFF = 2.5  # SG-SG 距离上限，判定二硫键（A）


def disulfide_residues(path, cutoff=SS_CUTOFF):
    """参与二硫键的半胱氨酸 {(chain, resi)}：任两 SG 距离 <= cutoff。"""
    sg = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[12:16].strip() != "SG":
                continue
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                resi = int(line[22:26])
            except ValueError:
                continue
            sg.append(((line[21], resi), xyz))
    out = set()
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            (ka, a), (kb, b) = sg[i], sg[j]
            if ka == kb:
                continue
            d2 = sum((x - y) ** 2 for x, y in zip(a, b))
            if d2 <= cutoff * cutoff:
                out.add(ka)
                out.add(kb)
    return out

def parse_atoms(path):
    """{chain: {resi: (wt, [(x,y,z), ...])}}，只收标准氨基酸的重原子。"""
    chains = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[16] not in (" ", "A"):
                continue
            aa = AA3_TO_1.get(line[17:20].strip())
            if aa is None:
                continue
            atom = line[12:16].strip()
            element = line[76:78].strip() if len(line) >= 78 else ""
            if (element or atom[:1]).upper() == "H":
                continue
            try:
                resi = int(line[22:26])
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            chains.setdefault(line[21], {}).setdefault(resi, (aa, []))[1].append(xyz)
    return chains


def min_dist(res_atoms, rec_atoms):
    best = float("inf")
    for ax, ay, az in res_atoms:
        for bx, by, bz in rec_atoms:
            d2 = (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
            if d2 < best:
                best = d2
    return best ** 0.5


def interface_sites(chains, rec, lig, radius, exclude=(), stats=None):
    rec_atoms = [xyz for res in chains.get(rec, {}).values() for xyz in res[1]]
    if not rec_atoms:
        sys.exit("受体链 %s 没有可用重原子（检查 --rec 与 PDB）" % rec)
    if not chains.get(lig):
        sys.exit("突变链 %s 没有可用残基（检查 --lig 与 PDB）" % lig)
    rows = []
    n_excluded = 0
    for resi in sorted(chains[lig]):
        wt, atoms = chains[lig][resi]
        d = min_dist(atoms, rec_atoms)
        if d > radius:
            continue
        if (lig, resi) in exclude:
            n_excluded += 1
            continue
        rows.append({"chain": lig, "resi": resi, "wt": wt, "min_dist": d})
    if stats is not None:
        stats["excluded"] = n_excluded
    return rows


def cif_to_pdb(src, dst):
    """mmCIF -> PDB（保留全部链与编号；AlphaFold3 的 model.cif 等）。"""
    from Bio.PDB import MMCIFParser, PDBIO
    struct = MMCIFParser(QUIET=True).get_structure("trim", src)
    io = PDBIO()
    io.set_structure(struct)
    io.save(dst)
    return len(list(struct.get_models())), sorted({c.id for c in struct.get_chains()})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb")
    ap.add_argument("--cif-to-pdb", metavar="CIF", help="把 mmCIF/AlphaFold3 cif 转成 PDB（--out 指定输出 pdb）")
    ap.add_argument("--rec", help="受体链，如 A 或 AB")
    ap.add_argument("--lig", help="突变链（单链），如 C")
    ap.add_argument("--radius", type=float, default=8.0)
    ap.add_argument("--out", help="输出 CSV；省略则打印到 stdout")
    ap.add_argument("--list-chains", action="store_true", help="列出 PDB 的链与残基数后退出")
    args = ap.parse_args(argv)

    if args.cif_to_pdb:
        out = args.out or os.path.splitext(args.cif_to_pdb)[0] + ".pdb"
        n_model, chains = cif_to_pdb(args.cif_to_pdb, out)
        print("%s -> %s（%d 个模型，链 %s）" % (args.cif_to_pdb, out, n_model, ",".join(chains)), file=sys.stderr)
        return 0
    if not args.pdb:
        ap.error("需要 --pdb（或用 --cif-to-pdb 转换 cif）")

    chains = parse_atoms(args.pdb)
    if not chains:
        sys.exit("%s 里没有标准氨基酸残基" % args.pdb)
    if args.list_chains:
        for chain in sorted(chains):
            nums = sorted(chains[chain])
            print("%s\t%d\t%d\t%d" % (chain, len(nums), nums[0], nums[-1]))
        return 0

    if not args.rec or not args.lig:
        sys.exit("需要 --rec 与 --lig")
    rec, lig = args.rec.strip().upper(), args.lig.strip().upper()
    if len(lig) != 1:
        sys.exit("--lig 必须是单链")
    if set(rec) & {lig}:
        sys.exit("--rec 与 --lig 不能重叠（%s / %s）" % (rec, lig))
    if args.radius <= 0:
        sys.exit("--radius 必须大于 0")
    for chain in rec + lig:
        if chain not in chains:
            sys.exit("%s 里没有链 %s" % (args.pdb, chain))

    ss = disulfide_residues(args.pdb)
    stats = {}
    rows = interface_sites(chains, rec, lig, args.radius, ss, stats)
    if not rows:
        sys.exit("%.1f A 内没有链 %s 的残基：检查 --rec/--lig 是否颠倒" % (args.radius, lig))

    out = args.out
    fh = open(out, "w", newline="") if out else sys.stdout
    try:
        w = csv.writer(fh)
        w.writerow(["chain", "resi", "wt", "min_dist"])
        for r in rows:
            w.writerow([r["chain"], r["resi"], r["wt"], "%.2f" % r["min_dist"]])
    finally:
        if out:
            fh.close()
            print("位点 %d 个（%s 链 %d 个残基中的 %.1f A 壳层，排除二硫键 Cys %d 个）-> %s"
                  % (len(rows), lig, len(chains[lig]), args.radius, stats.get("excluded", 0), out),
                  file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

