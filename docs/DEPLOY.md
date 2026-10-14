# Deploying TOSCA on a new server

This is the short runbook for standing the pipeline up on a fresh machine
and doing a first real run. Full parameter/output reference is in
[`USER_MANUAL.md`](USER_MANUAL.md).

## 1. What the target server needs

| Requirement | Notes |
|---|---|
| **Nextflow ≥ 24.04** | `curl -s https://get.nextflow.io \| bash` then move `nextflow` onto `PATH`. Needs Java 17+. |
| **A runtime**: Docker, Singularity/Apptainer, **or Conda** | Every step declares both a pinned container and a Conda spec. `-profile docker` is the most-tested; `-profile conda` is supported (see §2b); `-profile singularity` converts the same images to `.sif`. |
| **Outbound HTTPS** | First run pulls ~40 GB of reference bundles from `ghcr.io` (public, no login) plus biocontainers from `quay.io` / `community.wave.seqera.io`. No credentials required. |
| **Disk** | ~90 GB for the reference cache (`ref_cache/`) + working space. A whole-exome run's `work/` can reach 100–250 GB. Put the checkout on a roomy filesystem. |
| **CPU / RAM** | 8 cores / 16 GB usable minimum. Resources auto-detect; `--max_cpus` / `--max_memory` only to cap below the box. |

No reference data or credentials travel with the package — everything is
fetched on first run and cached under `ref_cache/`.

## 2. Unpack

```bash
tar -xzf tosca-pipeline-<hash>.tar.gz
cd tosca-pipeline
nextflow -version        # confirm >= 24.04
docker run --rm hello-world   # confirm docker works for this user
```

## 2b. Running with `-profile conda` (no Docker)

Every process has a Conda spec; `-profile conda` builds one env per tool on
the first run (~13 envs). All specs were solve-verified on
`conda-forge` + `bioconda` (2026-09-09).

**Use miniforge**, not plain miniconda — it ships the fast libmamba solver
and `mamba`. With a classic solver the first run can take hours and may hit
the 2 h per-env `createTimeout`.

```bash
# install miniforge if not present
curl -L -o miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash miniforge.sh -b -p "$HOME/miniforge3" && eval "$("$HOME/miniforge3/bin/conda" shell.bash hook)"

conda config --set channel_priority strict     # bioconda needs this

# then just add -profile conda to any run:
nextflow run main.nf -profile conda \
    --input my_samplesheet.csv --outdir results_case01 \
    --tissue_type FFPE --target_bed capture.bed -resume
    # resources auto-detect
```

Notes:
- **Clean shell.** Don't launch the pipeline from a shell that has another
  Conda/Anaconda env activated or a `PERL5LIB` / `PYTHONPATH` exported — those
  leak into every task and break tools that ship their own copies (VEP is
  Perl; a stray `PERL5LIB` gives `Can't locate DBI.pm in @INC`). The
  ENSEMBL_VEP / VCF2MAF steps now `unset PERL5LIB` defensively, but the
  cleanest setup is: `conda deactivate` any base/other env, keep only
  `nf-env` (Nextflow + Java) active, `unset PERL5LIB PYTHONPATH`.
- Envs are cached under `work/conda/` (keyed by spec hash) — they survive
  `-resume` but a `work/` wipe rebuilds them. To persist them elsewhere, set
  `conda.cacheDir` in a `-c` config.
- If `mamba` is in the base env you can also add
  `conda.useMamba = true` via `-c yourconf.config` for extra speed.
- `--refs_source ghcr` (default) still works under conda — the bundle
  fetcher's `oras`/`zstd`/`jq` come from conda-forge. `--refs_source url`
  needs the `ghcr.io/mateusfalco/tosca-ref-tools:1` image (aria2/wget/gawk/
  tar; see `containers/ref-tools/Dockerfile` — replaced the old,
  never-Dockerfile'd `mlfalco/nexus-6-tosca:latest` Docker Hub image
  2026-10-06) and is Docker/Singularity-only; stay on the default `ghcr`
  under conda.
- All images pull anonymously **except** `tosca-bwa-samtools:0.7.15-1.9`
  and `tosca-ref-tools:1`, until each one's GHCR package is flipped Public
  (one-time per package, GitHub → Packages → `<package name>` → Package
  settings → Change visibility — same as `tosca-fetch`; the API route for
  this returns 404 for this account, confirmed 2026-10-06, so it has to be
  done via the web UI). Under `-profile conda` neither is relevant (the
  Conda specs are used instead).

## 3. Smoke test (chr21, ~20 min once references are cached)

The chr21 test FASTQs are **not** in the code package (≈360 MB). Copy the
`data/chr21_test/` directory from the source machine, or skip straight to
your real sample in step 4.

```bash
nextflow run main.nf -profile docker \
    --input samplesheet_chr21_test.csv \
    --outdir results_chr21_smoke \
    --tissue_type FF \
    --target_bed data/chr21_test/chr21.bed \
    -resume
```

The **first** run also downloads the reference bundles (FASTA + BWA index,
GATK VCFs, VEP cache) — expect 30–60 min of fetch before alignment starts,
one time only. Success = `results_chr21_smoke/07_maf_annotated/*.maf` exists
and is non-empty.

## 4. Real sample(s)

Samplesheet (`my_samplesheet.csv`), absolute paths. One row per FASTQ pair;
**several rows with the same `sample` = multiple lanes** (aligned, merged,
then deduped together). `fastq_1` may also be a `.bam` (`fastq_2` empty).

```csv
patient,sample,lane,fastq_1,fastq_2
CASE01,CASE01_T,L001,/data/CASE01_S1_L001_R1.fastq.gz,/data/CASE01_S1_L001_R2.fastq.gz
CASE01,CASE01_T,L002,/data/CASE01_S1_L002_R1.fastq.gz,/data/CASE01_S1_L002_R2.fastq.gz
CASE02,CASE02_T,L001,/data/CASE02_S2.bam,
```

```bash
nextflow run main.nf -profile docker \
    --input my_samplesheet.csv \
    --outdir results_batch \
    --tissue_type FFPE \              # or FF
    --target_bed /path/to/capture_kit.bed \
    -resume
```

- **Resources auto-detect.** Add `--max_cpus N --max_memory M.GB` only to
  stay under a shared box (e.g. `--max_cpus 48 --max_memory 252.GB`).
- **`--tissue_type FFPE`** turns on the read-orientation-model artifact
  filter — use it for any formalin-fixed material; `FF` for fresh-frozen.
- **`--target_bed`** — the capture-kit BED for a WES/panel run. Omit only
  for WGS. For a targeted panel also consider `--hires_contam` (denser
  contamination resource — see USER_MANUAL §13).
- **`-resume`** — safe to add always; re-uses unchanged steps.
- `report` / `timeline` / `trace` / `dag` land in
  `results_batch/pipeline_info/` automatically.

Primary output: `results_case01/07_maf_annotated/<sample>.maf`.

## 5. Optates you may want

| Flag | When |
|---|---|
| `--annotation_mode latest` | fresh cohort for `maftools`/`TCGAbiolinks` — Ensembl 116, gnomAD v4.1, MANE (default `gdc` = Ensembl 104, matches the SEQC2 validation) |
| `--clinical` | diagnostic use — hotspot rescue + tiered MAF + recall-weighted filter (USER_MANUAL §11) |
| `--calling_mode strict_gdc` | maximum GDC algorithmic parity |
| `--refs_source url` | air-gapped / GHCR unreachable — fetches references from upstream URLs and builds indexes locally instead of pulling the bundles |

## 6. HPC / shared filesystem

- Point `--ref_cache_dir` at shared storage so all users/runs share one
  ~90 GB reference copy: `--ref_cache_dir /shared/tosca/ref_cache`.
- Same for `--singularity_cache_dir` under `-profile singularity`.
- Add your scheduler executor in a site config and pass it with `-c`:
  ```
  // site.config
  process.executor = 'slurm'
  process.queue    = 'normal'
  ```
  `nextflow run main.nf -c site.config -profile singularity ...`
- Raise `--max_cpus` and `--scatter_count` to the node size.

## 7. Updating later

The package is a snapshot of git commit `<hash>`. To move to a newer
version, either drop in a fresh tarball (keep `ref_cache/` — it's
version-independent) or, if the box can reach the private repo,
`git pull`.
