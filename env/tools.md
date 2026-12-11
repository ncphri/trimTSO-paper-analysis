# Environment / tool versions (measured 2026-12-09 plus recorded values at paper-execution time)

## Trimming / comparison tools
| Tool | Version | Provenance | Notes |
|---|---|---|---|
| trimTSO | built with g++ 13.3.0 `-O2 -std=c++17 -pthread -lz` | published tagged build in the tool repository | paper version |
| cutadapt | 4.4 | measured 2026-12-09 | x7/x10/x11 and -O sweep |
| fastp | 0.23.2 | recorded (internal archive, ext67) | fastp arm (negative-control inputs) |

## Downstream analysis (docker image `ngye/pafum:2.2.3b`, `/opt/conda/envs/pafum-env`)
| Tool | Version | Provenance |
|---|---|---|
| kraken2 | 2.17.1 | measured 2026-12-09 (docker exec) |
| kraken2 DB | k2_pluspf_20260226 | recorded (RUN commands in scripts/downstream/kraken2/) |
| megahit | MEGAHIT v1.2.9 | measured 2026-12-09 |
| QUAST | 5.2.0 (python 3.12.3 venv + pip quast + setuptools shim) | recorded (internal archive) |
| blastn | 2.17.0+ | measured 2026-12-09 (docker exec); "2.2.3b" in internal notes is the docker image tag (ngye/pafum:2.2.3b), not the blastn version |
| hisat2 | 2.2.2 (same docker image) | measured 2026-12-09 (human-read removal, ext65 series) |

## Run-option records
- kraken2: `--db k2_pluspf_20260226 --confidence 0.05 --threads N --memory-mapping --paired` (see scripts/downstream/kraken2/k2_x10.sh)
- megahit: recipe `--min-contig-len 200` (see scripts/downstream/assembly/mega_run.sh)
- QUAST: metagenomic, reference-free, `-m 200` (sensitivity run `-m 500`), `-t 12`
- human-read removal (public-data preparation, ext65 series): hisat2 2.2.2 (human genome reference recorded in the internal archive) -> kraken2 eukaryote removal at pair level; removal applied to raw reads (before trimming).

## Execution environment
- analysis host: x86_64 Linux, Ubuntu-family (g++ 13.3.0)
- conda env: pafum-env (inside docker image ngye/pafum:2.2.3b)

> Note (2026-12-11): internal build labels (work arms) and internal-build md5 lines were removed
> from this file at the author's request. External tool version records above are kept as the
> provenance for the README's version statements; the internal-build md5 records remain in the
> internal archive.
