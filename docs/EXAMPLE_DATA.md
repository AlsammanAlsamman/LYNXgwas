# Example data

A fresh LYNXgwas install has no projects. The home page offers the article's example data — the 35
GWAS datasets of the validation corpus (7 diseases × 5, GRCh37) with every analysis already run — as
one download from Zenodo. One click on **Download** does the rest; **Not now** hides the banner, and
the toolbar's **Example data** button brings it back. The banner is only shown when the example projects are not in the
workspace yet (installed by the app or not); if some are, installing adds only the missing ones.

## What the user gets

The 35 dataset projects and the 4 meta-analysis projects, the cross-dataset run over the 35 datasets (the Locus Serpent Plot and the Gene
Constellation) with their joint fine-mapping (mvSuSiE) runs, and the Roadmap histone peaks. Everything
can be browsed: the viewer, every tool's latest result at every locus, the summary pages, heritability,
enrichment, the cross-dataset views.

The projects are **results only**: the GWAS summary statistics are not included (they belong to the
consortia that published them) and neither are the LD matrices and other intermediates the app rebuilds.
Such a project carries `"results_only": true` in its `project.json`:

- it always counts as up to date (its inputs are missing by design, not changed), and the home page shows
  it as *Example data*, without the Reprocess and QC buttons;
- the server refuses, with an explanation, everything that needs the summary statistics: building the
  analysis inputs, running a tool, heritability runs, the sample-size correction, QC and locus edits
  (`RESULTS_ONLY_BLOCKED` in `LocalServer`);
- setting the project's GWAS file to the original summary statistics (Edit) turns it back into a normal
  project, which can then be reprocessed.

## How the install works

`ExampleDataInstaller` (desktop app; endpoints under `/api/example-data/`):

1. **Find the pack**: the latest version of the Zenodo record in `config/example_data.json`
   (`zenodo_record`, or `DEFAULT_ZENODO_RECORD` in the code; record 25582087,
   [doi:10.5281/zenodo.25582087](https://doi.org/10.5281/zenodo.25582087)), via
   `https://zenodo.org/api/records/<id>/versions/latest`. A `url` with `size` and `md5`/`sha256` can be
   configured instead. The record also holds the source code of both editions; the installer takes only its
   `lynxgwas-example-data-v<N>.zip` file, and the data version from that name. **Install from a file** skips
   this and uses a zip already on disk.
2. **Check disk space** for the download, the unpacked pack and the gene annotation.
3. **Download** into `example-data/<file>.part`, continuing a partial download when the server allows
   it, retrying on connection errors. Only HTTPS redirects are followed.
4. **Verify** the size and the MD5 (Zenodo's) and/or SHA-256; a damaged file is deleted.
5. **Unpack** into `example-data/staging/`, refusing any entry outside it or outside the pack's known
   folders (`projects/`, `output/`, `regulatory_data/`), and stopping if it unpacks to more than it declares.
6. **Fill in paths**: the pack stores machine paths as placeholders (`@@LYNX_WORKSPACE@@`, …);
   `pack.json` lists the files that contain one, and only those are rewritten.
7. **Gene annotation**: the projects use GENCODE v37lift37 (GRCh37). If `resources/` lacks it, it is
   downloaded from GENCODE (69 MB, 1.7 GB unpacked).
8. **Merge**: projects, cross-dataset runs and joint fine-mapping runs are moved into the workspace. Any
   with a name already present is skipped and reported, never replaced. Regulatory peak files are only
   added where missing. The pip launcher's untouched `getting-started` placeholder is removed.
9. The cross-dataset runs are loaded without a restart; the downloaded zip is deleted.

Cancel keeps the download for the next try. The state (installed version, banner dismissed) is in
`example-data/state.json`.

## Building a new pack

`scripts/export_example_data.py` builds the pack from a processed workspace: the latest run of each tool
at each locus without its bulky inputs, the viewer data (without the `.js` duplicates of the `.json`
files), the chosen cross-dataset runs and their mvSuSiE runs, and the regulatory peaks. Machine paths
become placeholders (`--map`), paths that only make sense on the building machine are cleared
(`--blank`), and `--leak` warns about any file that still names the machine.

Version 1 was built with:

```
T=C:/Users/<user>/AppData/Local/Temp
python scripts/export_example_data.py \
  --workspace $T/claude/scz-full-demo/workspace \
  --jobs d5924980-27fb-497a-8443-1ebc69d076e1 ef832895-6854-454d-9265-bcd5f7acf9f5 \
  --map "$T/claude/scz-full-demo/workspace=@@LYNX_WORKSPACE@@" \
  --map "$T/claude/scz-full-demo/ref1000g=@@LYNX_REF_PANEL@@" \
  --map "$T/claude/scz-full-demo=@@LYNX_GWAS@@" \
  --map "$T/claude/disease-demos=@@LYNX_GWAS@@" \
  --map "C:/Users/<user>/Documents/mygithub/LYNXgwas/resources=@@LYNX_RESOURCES@@" \
  --map "C:/Users/<user>/Documents/mygithub/LYNXgwas=@@LYNX_APP@@" \
  --map "C:/Users/<USER~1>/AppData/Local/Temp/claude/scz-full-demo/workspace=@@LYNX_WORKSPACE@@" \
  --blank "C:/Users/<user>/R/mvsusie-lib" \
  --leak <user> --leak "<USER~1>" \
  --out ../LYNXgwas-example-data --version 1
```

It gave `lynxgwas-example-data-v1.zip`: 803 MB, 3.25 GB unpacked, 112,042 files, 30 projects (rebuilt on 9 Oct 2026 with the corrected LD triangles).
Version 2 (9 Nov 2026) is the same command on the rebuilt corpus (PLINK clumping in all 30 datasets) with
`--jobs be21b910-736f-4a76-a9c4-5eba3592b68c` only (one run gives both the Serpent Plot and the Gene Constellation)
and `--version 2`: `lynxgwas-example-data-v2.zip`, 788 MB, 3.25 GB unpacked, 112,191 files, 30 projects, 742 joint
fine-mapping runs. The export now leaves out `heritability/*.sumstats.gz` (the munged GWAS, derived from the summary
statistics). Version 1 has the loci of 10 datasets defined without clumping and must not be published.

Version 4 (21 Nov 2026) adds systemic lupus erythematosus (five datasets, `sle-` projects; Wang 2021 is East Asian and
names an `eas_grch37` panel, which results-only projects never read): 35 projects, one cross-dataset run
(`--jobs 0639ba6e-47f9-4834-9a6b-6284ebdb85de`), `--skip meta-demo-alz meta-demo-ibd meta-demo-ra meta-demo-sle`, an
extra `--map "<EAS panel folder>=@@LYNX_REF_PANEL@@"`, `--version 4`:
`lynxgwas-example-data-v4.zip`, 756 MB, 3.27 GB unpacked, 116,496 files. The export now also leaves out the null-SNP
z-score caches (`cache/mvsusie_null_z*.rds`, `cache/null_z_hm3.bin`): derived from the summary statistics, rebuilt
by the app when needed. Import-tested with the server's `import-pack` (35 added, every placeholder rewritten).

Version 5 (22 Dec 2026) adds the four meta-analysis projects (`meta-demo-alz`, `meta-demo-ibd`, `meta-demo-ra`,
`meta-demo-sle`, each with `disease.name` set in its config so that it keeps its reference epigenome), the lupus
regulatory enrichment on Roadmap E032 (primary B cells from peripheral blood, `regulatory_data/E032`) and the
corrected allele-frequency source of the sample-size check. Same command as version 4 without `--skip`, with
`--map "D:/<lupus data folder>=@@LYNX_GWAS@@"` next to the EAS panel map, and `--version 5`:
`lynxgwas-example-data-v5.zip`, 792 MB, 3.59 GB unpacked, 128,466 files, 39 projects. The export now also leaves
out each project's own GWAS file at the top level of the project (`meta_gwas.tsv.gz` of a meta-analysis).
Install-tested on the desktop from a URL (39 added, every endpoint of every project answering) and with the
server's `import-pack` (39 added, every placeholder rewritten).

Publish a new pack as a new version of the same Zenodo record; the app always takes the latest.

To test without Zenodo, serve the zip locally and point a workspace's `config/example_data.json` at it
(`url`, `file`, `size`, `md5`); a second instance can run next to the first with `-Dlynxgwas.port=8790`.

## Export and import of your own projects

The same pack format moves any projects between workspaces or computers.

**Export** (home page toolbar) lists the projects; tick one or many. Two options:

- *Include the GWAS summary statistics*: the input file of each project goes into the zip
  (`projects/<id>/input/`). Such a project arrives fully usable and up to date; it can be re-run once the
  importing workspace has the reference panel. Without this option the projects arrive as results only,
  like the example data, and the zip stays small.
- *Include the cross-dataset runs* (on by default): every Gene Constellation / Locus Serpent Plot run whose
  datasets are all among the chosen projects, with its joint fine-mapping runs.

The zip is written to `exports/` in the workspace (`lynxgwas-project-<id>-<date>.zip` or
`lynxgwas-projects-<n>-<date>.zip`) and offered as a download. Like the example pack it leaves out what
LYNXgwas rebuilds (LD matrices, reference-panel subsets, superseded runs) and stores machine paths as
placeholders; `pack.json` has `"kind": "projects"`, whether the summary statistics are included, and the
gene annotations the projects use (fetched from GENCODE on import when they are GENCODE files).

**Import** (toolbar) takes such a zip, or the example-data zip, and installs it with the same steps and
progress as the example data. Projects that arrive with their summary statistics are stamped as up to date
for the new paths; projects or runs whose name already exists are skipped and reported, never replaced.

Endpoints: `POST /api/pack/export` `{"ids": [...], "include_gwas": bool, "include_runs": bool}`,
`GET /api/pack/export-progress`, `POST /api/pack/export-cancel`, `GET /api/pack/download?file=<name>`,
`POST /api/pack/import` `{"path": "<zip>"}` (progress at `/api/example-data/progress`).
