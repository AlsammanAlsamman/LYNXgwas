"""Promoter-capture Hi-C links (Javierre et al. 2016, Cell 167:1369) as a regulatory-links pack in the scE2G format.

Source: PCHiC_peak_matrix_cutoff5.txt.gz from https://osf.io/u8tzp (Detected interactions/PCHi-C; CC-BY 4.0), GRCh37,
CHiCAGO scores for 17 blood cell types. For every cell type, each cis interaction with CHiCAGO score >= 5 gives one
row per gene of the baited promoter: the element is the other-end HindIII fragment, the gene is the bait's gene.
  class          promoter (other end is itself a baited promoter), genic (overlaps a GENCODE gene body), intergenic
  e2g, e2g_raw   the CHiCAGO score in that cell type (not a probability; >= 5 is the authors' cutoff)
  tss            the gene's TSS from GENCODE v37 (lift37 for GRCh37, the GRCh38 file for GRCh38)
  d38/dtss38/dlen38  GRCh38 as offsets from GRCh37 (as in the scE2G pack); fragments that do not lift are dropped
Writes <out>/<cell type>.tsv.gz and <out>/manifest.json, read by Sce2gLinks as a second source ("PCHi-C").

    python -I scripts/regulatory/build_pchic_pack.py <PCHiC_peak_matrix_cutoff5.txt.gz> <gencode37lift37.gff3>
           <gencode37.gff3> <hg19ToHg38.over.chain(.gz)> <out dir>
"""
import bisect
import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict

from pyliftover import LiftOver

CUTOFF = 5.0
CELLS = [  # column, id, label, lineage
    ("Mon", "pchic_Mon", "Monocytes", "Myeloid"), ("Mac0", "pchic_Mac0", "Macrophages M0", "Myeloid"),
    ("Mac1", "pchic_Mac1", "Macrophages M1", "Myeloid"), ("Mac2", "pchic_Mac2", "Macrophages M2", "Myeloid"),
    ("Neu", "pchic_Neu", "Neutrophils", "Myeloid"), ("MK", "pchic_MK", "Megakaryocytes", "Megakaryocyte/erythroid"),
    ("EP", "pchic_EP", "Endothelial precursors", "Endothelial"), ("Ery", "pchic_Ery", "Erythroblasts", "Megakaryocyte/erythroid"),
    ("FoeT", "pchic_FoeT", "Fetal thymus", "T"), ("nCD4", "pchic_nCD4", "Naive CD4+ T", "T"),
    ("tCD4", "pchic_tCD4", "Total CD4+ T", "T"), ("aCD4", "pchic_aCD4", "Activated CD4+ T", "T"),
    ("naCD4", "pchic_naCD4", "Non-activated CD4+ T", "T"), ("nCD8", "pchic_nCD8", "Naive CD8+ T", "T"),
    ("tCD8", "pchic_tCD8", "Total CD8+ T", "T"), ("nB", "pchic_nB", "Naive B", "B"), ("tB", "pchic_tB", "Total B", "B")]
COLS = ["chr", "start", "end", "class", "gene", "tss", "self_promoter", "e2g", "e2g_raw", "abc", "kendall", "arc",
        "d38", "dtss38", "dlen38"]
CITATION = ("Javierre BM, Burren OS, Wilder SP, et al. Lineage-specific genome architecture links enhancers and "
            "non-coding disease variants to target gene promoters. Cell 2016;167:1369-1384. Data: https://osf.io/u8tzp (CC-BY 4.0)")


def genes(gff):
    """gene_name -> (chr, tss) and per-chromosome sorted gene bodies [(start, end)]."""
    tss, bodies = {}, defaultdict(list)
    op = gzip.open if gff.endswith(".gz") else open
    with op(gff, "rt", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            name = attrs.get("gene_name")
            chrom, s, e = p[0], int(p[3]), int(p[4])
            bodies[chrom].append((s, e))
            if name and name not in tss:
                tss[name] = (chrom, s if p[6] == "+" else e)
    for c in bodies:
        bodies[c].sort()
    return tss, bodies


def overlaps(bodies, chrom, s, e):
    b = bodies.get(chrom, [])
    i = bisect.bisect_right(b, (e, 1 << 40))
    for k in range(i - 1, max(-1, i - 400), -1):  # gene bodies starting before the fragment's end
        if b[k][1] >= s:
            return True
    return False


def main(matrix, gff37, gff38, chain, out):
    os.makedirs(out, exist_ok=True)
    tss37, bodies37 = genes(gff37)
    tss38, _ = genes(gff38)
    lo = LiftOver(chain)

    def lift(chrom, pos):
        r = lo.convert_coordinate(chrom, pos)
        return r[0][1] if r and r[0][0] == chrom else None

    rows = defaultdict(dict)  # cell id -> {(chr, start, end, gene): row}
    frag38 = {}
    with gzip.open(matrix, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        ix = {c: h.index(c) for c in h}
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if p[ix["dist"]] == "NA" or p[ix["baitChr"]] != p[ix["oeChr"]] or p[ix["baitName"]] in ("NA", "."):
                continue
            chrom = "chr" + p[ix["oeChr"]]
            s, e = int(p[ix["oeStart"]]) - 1, int(p[ix["oeEnd"]])  # 1-based fragment -> (start, end]
            gnames = [g for g in p[ix["baitName"]].split(";") if g in tss37 and tss37[g][0] == chrom]
            if not gnames:
                continue
            scores = {}
            for col, cid, _, _ in CELLS:
                try:
                    v = float(p[ix[col]])
                except ValueError:
                    continue
                if v >= CUTOFF:
                    scores[cid] = v
            if not scores:
                continue
            key = (chrom, s, e)
            if key not in frag38:
                s38, e38 = lift(chrom, s), lift(chrom, e)
                frag38[key] = (s38, e38) if s38 is not None and e38 is not None and e38 > s38 else None
            if frag38[key] is None:
                continue
            s38, e38 = frag38[key]
            cls = "promoter" if p[ix["oeName"]] != "." else ("genic" if overlaps(bodies37, chrom, s, e) else "intergenic")
            for g in gnames:
                t37 = tss37[g][1]
                t38 = tss38[g][1] if g in tss38 and tss38[g][0] == chrom else lift(chrom, t37)
                if t38 is None:
                    continue
                d = s38 - s
                for cid, v in scores.items():
                    k = (chrom, s, e, g)
                    old = rows[cid].get(k)
                    if old is None or v > float(old[7]):
                        sv = f"{v:.4g}"
                        rows[cid][k] = [chrom, str(s), str(e), cls, g, str(t37), "0", sv, sv, "", "", "",
                                        str(d), str((t38 - t37) - d), str((e38 - s38) - (e - s))]
    manifest = {"resource": "PCHi-C", "title": "Promoter-capture Hi-C links (Javierre et al. 2016, 17 blood cell types)",
                "citation": CITATION, "threshold": f"CHiCAGO score >= {CUTOFF:g} (the authors' cutoff)",
                "score": "CHiCAGO score (e2g column), not a probability",
                "builds": "GRCh37 (original) and GRCh38 lifted with the UCSC hg19ToHg38 chain, stored as offsets",
                "columns": COLS, "group": "PCHi-C (blood)", "cell_types": []}
    for col, cid, label, lineage in CELLS:
        fn = cid + ".tsv.gz"
        path = os.path.join(out, fn)
        rs = sorted(rows[cid].values(), key=lambda r: (r[0], int(r[1]), r[4]))
        with gzip.open(path, "wt", encoding="utf-8", newline="") as w:
            w.write(f"# PCHi-C {label}; Javierre et al. 2016 (osf.io/u8tzp); CHiCAGO >= {CUTOFF:g}; GRCh37 + GRCh38 offsets\n")
            w.write("\t".join(COLS) + "\n")
            for r in rs:
                w.write("\t".join(r) + "\n")
        manifest["cell_types"].append({"id": cid, "label": label + " (PCHi-C)", "group": "PCHi-C (blood)",
                                       "lineage": lineage, "file": fn, "pairs": len(rs), "bytes": os.path.getsize(path),
                                       "md5": hashlib.md5(open(path, "rb").read()).hexdigest(),
                                       "source": "https://osf.io/download/63hh4/ (column " + col + ")"})
        print(f"{label}: {len(rs)} pairs", flush=True)
    json.dump(manifest, open(os.path.join(out, "manifest.json"), "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:6])
