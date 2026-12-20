"""Protein sequence analysis: composition, molecular weight, hydropathy (GRAVY)
and C2H2 zinc-finger motif scan. Default target: human ZBTB7A (UniProt O95365).

Usage:
    python analyze_protein.py                 # downloads O95365 from UniProt
    python analyze_protein.py --fasta my.fa   # use a local FASTA file
"""
import argparse
import re
import urllib.request
from collections import Counter

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"

# Average residue masses (Da); one water (18.015) is added per chain.
MASS = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
        "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
        "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
        "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}

# Kyte-Doolittle hydropathy scale.
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
      "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
      "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}

# Classic C2H2 zinc finger: C-x2-4-C-x12-H-x3-5-H
ZF_PATTERN = re.compile(r"C.{2,4}C.{12}H.{3,5}H")


def read_fasta(text):
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    header = lines[0].lstrip(">")
    seq = "".join(lines[1:]).upper()
    return header, seq


def fetch_uniprot(acc):
    with urllib.request.urlopen(UNIPROT_URL.format(acc=acc), timeout=30) as r:
        return r.read().decode()


def analyze(seq):
    clean = [a for a in seq if a in MASS]
    n = len(clean)
    comp = Counter(clean)
    mw = sum(MASS[a] for a in clean) + 18.015
    gravy = sum(KD[a] for a in clean) / n
    zfs = [(m.start() + 1, m.end(), m.group()) for m in ZF_PATTERN.finditer(seq)]
    return {"length": n, "mw_kda": mw / 1000, "gravy": gravy, "comp": comp, "zfs": zfs}


def write_report(header, res, path="results.md"):
    lines = [f"# Analysis: {header}", "",
             f"- Length: {res['length']} aa",
             f"- Molecular weight: {res['mw_kda']:.1f} kDa",
             f"- GRAVY (hydropathy): {res['gravy']:.3f}",
             f"- C2H2 zinc-finger motifs found: {len(res['zfs'])}", "",
             "| # | Start | End | Motif |", "|---|-------|-----|-------|"]
    for i, (s, e, m) in enumerate(res["zfs"], 1):
        lines.append(f"| {i} | {s} | {e} | `{m}` |")
    lines += ["", "## Amino acid composition (%)", "", "| AA | % |", "|----|---|"]
    for aa, c in sorted(res["comp"].items(), key=lambda x: -x[1]):
        lines.append(f"| {aa} | {100 * c / res['length']:.1f} |")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def plot_composition(res, path="composition.png"):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping plot (pip install matplotlib)")
        return
    aas = sorted(res["comp"])
    vals = [100 * res["comp"][a] / res["length"] for a in aas]
    plt.figure(figsize=(8, 4))
    plt.bar(aas, vals)
    plt.ylabel("Percent of sequence")
    plt.title("Amino acid composition")
    plt.tight_layout()
    plt.savefig(path, dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession", default="O95365")
    ap.add_argument("--fasta", help="local FASTA file instead of UniProt download")
    args = ap.parse_args()
    text = open(args.fasta).read() if args.fasta else fetch_uniprot(args.accession)
    header, seq = read_fasta(text)
    res = analyze(seq)
    write_report(header, res)
    plot_composition(res)
    print(f"Done: {res['length']} aa, {len(res['zfs'])} zinc-finger motifs. See results.md")
