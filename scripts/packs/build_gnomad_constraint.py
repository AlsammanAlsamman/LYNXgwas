"""Build the gnomAD gene-constraint pack from gnomAD v4.1 constraint_metrics.tsv.

One row per gene (Ensembl gene id, stable across GRCh37 and GRCh38): the MANE Select transcript, else the canonical
one. Columns: gene_id, gene, pLI, LOEUF (upper bound of the LoF observed/expected 90% CI), lof_oe, mis_z, syn_z,
flags. Genes with no usable transcript are left out.

    python -I scripts/packs/build_gnomad_constraint.py <constraint_metrics.tsv> <out.tsv>
"""
import csv, sys


def main(src, out):
    best = {}
    with open(src, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = (r.get("gene_id") or "").split(".")[0]
            if not gid.startswith("ENSG"):
                continue
            rank = 0 if r.get("mane_select") == "true" else 1 if r.get("canonical") == "true" else 9
            if rank == 9 or r.get("lof.oe_ci.upper") in ("", "NA", None):
                continue
            if gid not in best or rank < best[gid][0]:
                best[gid] = (rank, r)
    cols = [("gene", "gene"), ("lof.pLI", "pLI"), ("lof.oe_ci.upper", "LOEUF"), ("lof.oe", "lof_oe"),
            ("mis.z_score", "mis_z"), ("syn.z_score", "syn_z"), ("constraint_flags", "flags")]
    with open(out, "w", encoding="utf-8", newline="") as w:
        w.write("gene_id\t" + "\t".join(c[1] for c in cols) + "\n")
        for gid in sorted(best):
            r = best[gid][1]
            vals = []
            for k, _ in cols:
                v = r.get(k) or ""
                try:
                    v = f"{float(v):.4g}" if k != "gene" and k != "constraint_flags" else v
                except ValueError:
                    pass
                vals.append(v.replace("\t", " "))
            w.write(gid + "\t" + "\t".join(vals) + "\n")
    print(len(best), "genes ->", out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
