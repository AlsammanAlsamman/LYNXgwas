"""Build the offline gnomAD allele-frequency pack (GRCh37) from the gnomAD v2.1.1 genome sites VCFs.

Streams each chromosome's VCF from the public gnomAD bucket (nothing large is stored) and keeps, for every PASS
biallelic SNV whose frequency reaches MIN_AF overall or in one of the large populations: chr, pos, rsid, ref, alt, AF overall and per
population (afr, amr, asj, eas, fin, nfe, oth; the v2.1.1 genomes have no South Asian group). Writes one gzipped TSV
per chromosome to <out>/parts/, then concatenates them into gnomad_v2.1.1_af_grch37.tsv.gz. A finished chromosome is
skipped on rerun, so the build can be resumed.

    python -I scripts/packs/build_gnomad_af.py <out dir> [--chroms 1,2,...] [--jobs 3] [--limit-mb N]
"""
import argparse, gzip, os, shutil, sys, time, urllib.request
from concurrent.futures import ProcessPoolExecutor

BASE = "https://gnomad-public-us-east-1.s3.amazonaws.com/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.{}.vcf.bgz"
POPS = ["afr", "amr", "asj", "eas", "fin", "nfe", "oth"]
KEYS = ["AF"] + ["AF_" + p for p in POPS]
MIN_AF = 0.001
FILTER_POPS = ["afr", "amr", "eas", "fin", "nfe"]  # asj and oth are small: one allele can pass MIN_AF there
HEADER = "chr\tpos\trsid\tref\talt\t" + "\t".join(k.lower() for k in KEYS) + "\n"


def info_values(info):
    """AF and per-population AF from the INFO field; the long vep annotation at its end is never parsed."""
    cut = info.find(";vep=")
    if cut > 0:
        info = info[:cut]
    out = {}
    for kv in info.split(";"):
        k, _, v = kv.partition("=")
        if k in KEYS:
            out[k] = v
    return out


def fmt(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return "NA"
    return "0" if x == 0 else f"{x:.4g}"


def build_chrom(args):
    chrom, out, limit = args
    part = os.path.join(out, "parts", f"chr{chrom}.tsv.gz")
    if os.path.exists(part):
        return chrom, "done before", 0
    tmp = part + ".tmp"
    t0, kept = time.time(), 0
    for attempt in range(5):
        try:
            req = urllib.request.urlopen(BASE.format(chrom), timeout=120)
            raw = req if not limit else LimitedReader(req, limit * 1024 * 1024)
            with gzip.open(raw, "rt", encoding="ascii", errors="replace") as vcf, gzip.open(tmp, "wt", compresslevel=6) as w:
                for line in vcf:
                    if line[0] == "#":
                        continue
                    f = line.split("\t", 8)
                    if f[6] != "PASS" or len(f[3]) != 1 or len(f[4]) != 1:
                        continue
                    v = info_values(f[7])
                    pops = [v.get("AF_" + p) for p in POPS]
                    big = [v.get("AF")] + [v.get("AF_" + p) for p in FILTER_POPS]
                    if max((float(x) for x in big if x not in (None, ".")), default=0.0) < MIN_AF:
                        continue
                    w.write(f"{f[0]}\t{f[1]}\t{f[2] if f[2] != '.' else ''}\t{f[3]}\t{f[4]}\t{fmt(v.get('AF'))}\t" +
                            "\t".join(fmt(x) for x in pops) + "\n")
                    kept += 1
            break
        except EOFError:
            if limit:  # a test run stops mid-block on purpose
                break
            raise
        except Exception as e:  # network drop: restart this chromosome
            print(f"chr{chrom}: attempt {attempt + 1} failed ({e}); retrying", flush=True)
            kept = 0
            time.sleep(30)
    else:
        return chrom, "FAILED", 0
    os.replace(tmp, part) if not limit else os.replace(tmp, part + ".test")
    return chrom, f"{kept} SNVs in {(time.time() - t0) / 60:.1f} min", kept


class LimitedReader:
    def __init__(self, r, n):
        self.r, self.n = r, n

    def read(self, k=-1):
        if self.n <= 0:
            return b""
        b = self.r.read(min(self.n, k if k and k > 0 else self.n))
        self.n -= len(b)
        return b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--chroms", default=",".join([str(c) for c in range(1, 23)] + ["X"]))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--limit-mb", type=int, default=0, help="test: read only this many MB per chromosome")
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, "parts"), exist_ok=True)
    chroms = a.chroms.split(",")
    with ProcessPoolExecutor(a.jobs) as ex:
        for chrom, msg, _ in ex.map(build_chrom, [(c, a.out, a.limit_mb) for c in chroms]):
            print(f"chr{chrom}: {msg}", flush=True)
    if a.limit_mb:
        return
    parts = [os.path.join(a.out, "parts", f"chr{c}.tsv.gz") for c in chroms]
    if not all(os.path.exists(p) for p in parts):
        sys.exit("some chromosomes failed; rerun to resume")
    final = os.path.join(a.out, "gnomad_v2.1.1_af_grch37.tsv.gz")
    with open(final, "wb") as w:
        w.write(gzip.compress(HEADER.encode()))
        for p in parts:  # gzip members concatenate into one valid gzip file
            with open(p, "rb") as r:
                shutil.copyfileobj(r, w)
    print("wrote", final)


if __name__ == "__main__":
    main()
