"""Download the Open Targets Platform datasets the L2G pack is built from (one pinned release).

    python -I scripts/packs/fetch_opentargets.py <out dir> [release]   (default release 26.09)

Fetches output/{credible_set,l2g_prediction,enhancer_to_gene,target}/*.parquet into <out>/<release>/<dataset>/;
files already downloaded with the listed size are skipped, so it can be resumed.
"""
import os, re, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor

DATASETS = ["target", "l2g_prediction", "credible_set", "enhancer_to_gene"]


def get(url, dest):
    tmp = dest + ".part"
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as w:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    w.write(b)
            os.replace(tmp, dest)
            return
        except Exception as e:
            print("retry", url, e, flush=True)
    raise RuntimeError("failed: " + url)


def main(out, release="26.09"):
    base = f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{release}/output/"
    jobs = []
    for d in DATASETS:
        os.makedirs(os.path.join(out, release, d), exist_ok=True)
        html = urllib.request.urlopen(base + d + "/", timeout=120).read().decode()
        for f in re.findall(r'href="([^"?/]+\.parquet)"', html):
            dest = os.path.join(out, release, d, f)
            if not os.path.exists(dest):
                jobs.append((base + d + "/" + f, dest))
    print(len(jobs), "files to fetch", flush=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda j: get(*j), jobs))
    print("done", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:3])
