# trimTSO-paper-analysis

Archive of **all scripts, tables and md5 manifests** used
for the analysis and validation behind the trimTSO paper (evaluation of
TSO-adapter junction-fragment removal in direct-RNA sequencing).

The trimTSO tool itself lives in a separate repository:
**https://github.com/ncphri/trimTSO** (adopted version, tag `v1.0.0`,
source md5 `bd981218...`; the compiled binary used in the frozen
validation runs has md5 `d32f8d68...`).

## 1. Contents / layout

```
arms/               Exact run commands for each experimental arm
                    (none / x7 / x10 / x11 / trimTSO;
                    internal development arms are documented only
                    in the internal archive)
  adapters/         TSO2.fa / TSO2H2.fa adapter FASTA (md5-verified copies)
scripts/
  synth/            Synthetic read generation (poolJ family, gen33.py / gen60.py,
                    seeds recorded)
  score/            Scoring (res13 = run_eb1129.py verbatim, junction type
                    classification = posclass24 family, new-criterion scoring =
                    scan60 family, lost-read aggregation = lost58_extract family)
  stats/            Statistical tests and summaries
  downstream/       Downstream analyses (blast, kraken2, assembly)
  data/             Small derived tables (e.g. real insert-size histogram)
results/
  external/ext70..74   External-dataset analyses: array-level detection,
                    fairness comparison, three metrics, read independence,
                    ONT mechanism, reproducibility after human-read removal
  recompute65/66  Independent recomputation runs
figures/            Figure/table generation scripts
  output/         Rendered figures (PDF / SVG / PNG) and tables (.tex)
md5/                md5 manifests and artifact records for all runs
env/                Tool/environment documentation (tools.md)
supplementary/      Supplementary tables and notes
```

## 2. Reproduction

Tool versions used on the analysis host:

| Tool      | Version |
|-----------|---------|
| fastp     | 0.23.2  |
| cutadapt  | 4.4     |
| kraken2   | 2.17.1  |
| hisat2    | (as recorded in `env/tools.md`) |
| trimTSO   | adopted build from https://github.com/ncphri/trimTSO, tag `v1.0.0` (source md5 `bd981218...`; frozen-run binary md5 `d32f8d68...`) |

The kraken2 value is the one measured on the analysis host (`docker exec`,
2026-12-09) and recorded in `env/tools.md`.

Arm commands under `arms/` are the exact invocations used; synthesis seeds and
md5 manifests under `md5/` pin every artifact. The generation seeds and launch
record for the held-out synthetic pools `poolJ2` / `poolJ3` (seeds 5102 / 5103)
are documented in `md5/poolj23_seed_record_20261211.txt`.

## 3. Notes on paths and hosts (provenance preserved verbatim)

- Paths inside the scripts (e.g. `work/extNN/...`, `/home/ngsuser/...`) are the
  **internal paths of the analysis execution host** at run time. `work/extNN/`
  is a placeholder for the volatile `/tmp` scratch run directories of the
  analysis host (NN = run number); the scratch trees themselves are not
  included here. Where a scratch path pointed at an artifact that is included
  in this archive, the path was rewritten to the archive-relative location.
  This public archive contains no internal work notes or bookkeeping memos.
- User/host references such as `ngsuser` and `192.168.1.32` (`.32`) appear in
  scripts, results and md5 manifests purely as run-provenance; they are
  private-LAN identifiers with no external meaning and grant no access. No
  runnable `ssh`/`scp`/`rsync` command lines are included.
- The files under `md5/` are **path-sanitized copies**: leading host path
  components (the internal analysis host home `/home/ngsuser/...` and the
  `/tmp` workspace (`/tmp/<run-dir>/...`, rewritten as `work/extNN/...`) were
  stripped to relative form and
  LAN IP addresses were replaced with the placeholder `<lan-host>`. md5
  values, basenames and line structure (line count, ordering) are verbatim,
  so verification still works by locating each file at the equivalent
  relative root and matching the hash column.
- The generators under `figures/` and the rendered artifacts under
  `figures/output/` reflect the **post-reframe versions** used for the
  manuscript's current tables and figures (updated 2026-12-11); the
  manifests under `md5/` describe the original collection snapshot
  (2026-12-10) and therefore pin the pre-reframe artifacts.
- On 2026-12-11, manifest lines referencing files that were removed from this
  public archive (the root-level memos `ARCHIVE_STATUS.md`,
  `PERSIST_20261210.md`, `SANITIZE_REPORT.md` and the 44 files formerly under
  `notes/`) were deleted from the three `md5/collected_manifest_*.txt` files;
  all remaining md5 values, basenames and line ordering are unchanged.
- On 2026-12-11, at the author's request, internal work labels were removed
  from the `figures/` generator scripts and from the derived data records
  (`*.tsv`): the P-series arm labels now appear as display labels (`trimTSO`,
  `trimTSO (RLB window)`, `trimTSO (NEB control)`) with the numeric values
  untouched, and internal development-build rows are omitted from the public
  records (the values remain in the internal archive). The three internal
  development-build sources under
  `results/external/ext70/bin/` (pre-publication `.cpp` builds) were
  deleted (the published, tagged build lives in the tool repository), and
  `env/tools.md` now records only external tool versions.
  On a second pass the same day, at the author's request, the remaining
  internal run labels were removed from the raw run logs, driver scripts,
  directory names, scoring outputs and md5 manifests: the P-series labels
  were renamed to the display labels (`trimTSO`, `trimTSO_RLB`,
  `trimTSO_NEB`) and every line or file recording an internal
  development build (the legacy comparison arms and their binaries and
  sources) was deleted; all such values remain in the internal archive. Note that this normalizes parts of the historical
  run records; md5 hash values themselves were not altered, and basenames
  and line ordering of the surviving manifest entries are unchanged.
- On 2026-12-11, a final scrub removed the remaining internal identifiers:
  the legacy comparator wrapper script was deleted; internal run IDs were
  renamed to `extNN` (directories, file names and in-file references; md5
  hash values unchanged); remaining internal arm labels were replaced by the
  display label `trimTSO` or by the placeholder `redacted` (development-build
  comparison wrapper); references to internal evaluation records were replaced
  by the generic phrase "internal evaluation record"; and scratch paths were
  rewritten to the `work/extNN/` placeholder domain described above.
- Everything else in this archive is kept **verbatim** — no further
  sanitization of run artifacts was applied.

## 4. Citation

Claro IM, Ramundo MS, Coletti TM, et al. *Rapid viral metagenomics using
SMART-9N amplification and nanopore sequencing.* Wellcome Open Research.
2021;6:241 (v2 2023). PMC10189296; PMID 37224315.

Tool repository: https://github.com/ncphri/trimTSO

## 5. Data availability

All analyses use publicly available data from the Sequence Read Archive:
**PRJNA1553525** and **PRJNA1535033**.
