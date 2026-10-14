# nf-TOSCA

A Nextflow pipeline for tumor-only somatic variant calling, reproducing the
GDC/TCGA GATK4 Mutect2 workflow and annotating calls to a GDC-compatible
MAF. Validated against the SEQC2 HCC1395 reference samples (see the
manuscript for full results).

This repository is a **minimal, quickstart-focused copy**: just what you
need to clone, smoke-test, and run the pipeline on your own data. It does
not include the full validation suite, benchmark data, or internal
R&D notes — see
[mateusfalco/tosca-nf](https://github.com/mateusfalco/tosca-nf) for those.

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 24.04 (needs Java 17+)
- One of: Docker, Singularity/Apptainer, or Conda/Mamba
- Outbound HTTPS (first run pulls ~40 GB of reference bundles from
  `ghcr.io`, no login required)

No reference data or credentials ship with this repository — everything is
fetched and cached on first run.

## Quickstart

```bash
git clone https://github.com/mateusfalco/nf-tosca.git
cd nf-tosca
nextflow -version        # confirm >= 24.04

# 1. Smoke test (chr21, ~20 min once references are cached, ~40 GB download
#    the first time only)
nextflow run main.nf -profile docker \
    --input samplesheet_chr21_test.csv \
    --outdir results_chr21_smoke \
    --tissue_type FF \
    --target_bed data/chr21_test/chr21.bed \
    -resume

# Success = results_chr21_smoke/07_maf_annotated/*.maf exists and is non-empty.
```

## Running on your own data

Copy `samplesheet.template.csv`, fill in your own sample(s) with absolute
paths, then:

```bash
nextflow run main.nf -profile docker \
    --input my_samplesheet.csv \
    --outdir results \
    --tissue_type FFPE \              # or FF
    --target_bed /path/to/capture_kit.bed \
    -resume
```

- `--tissue_type FFPE` turns on the FFPE-specific read-orientation filter;
  use `FF` for fresh-frozen material.
- `--calling_mode strict_gdc` switches to the maximum-GDC-parity mode
  (default is `tosca_improved`, the validated, higher-accuracy filter
  stack — see the manuscript for the trade-off).
- No Docker? Add `-profile conda` or `-profile singularity` instead.

Full parameter reference, output layout, and a deploy runbook for a fresh
server are in [`docs/USER_MANUAL.md`](docs/USER_MANUAL.md) and
[`docs/DEPLOY.md`](docs/DEPLOY.md).

## License

MIT — see [`LICENSE`](LICENSE).
