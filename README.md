# nf-TOSCA

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed.svg?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/singularity/)
[![run with conda](https://img.shields.io/badge/run%20with-conda-44A833.svg?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![GATK4](https://img.shields.io/badge/GATK-4.2.4.1-4C72B0.svg)](https://gatk.broadinstitute.org/)
[![VEP](https://img.shields.io/badge/Ensembl%20VEP-116.2-6DBCDB.svg)](https://www.ensembl.org/info/docs/tools/vep/index.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23424796.svg)](https://doi.org/10.5281/zenodo.23424796)
[![Preprint](https://img.shields.io/badge/preprint-Research%20Square-red.svg)](https://doi.org/10.21203/rs.3.rs-11382231/v1)

![GitHub stars](https://img.shields.io/github/stars/mateusfalco/nf-tosca?style=flat&color=yellow)
![GitHub forks](https://img.shields.io/github/forks/mateusfalco/nf-tosca?style=flat)
![GitHub issues](https://img.shields.io/github/issues/mateusfalco/nf-tosca?style=flat)
![GitHub last commit](https://img.shields.io/github/last-commit/mateusfalco/nf-tosca?style=flat)

A Nextflow pipeline for tumor-only somatic variant calling, reproducing the
GDC/TCGA GATK4 Mutect2 workflow and annotating calls to a GDC-compatible
MAF. Validated against the SEQC2 HCC1395 reference samples — see the
[preprint](https://doi.org/10.21203/rs.3.rs-11382231/v1) for full results
(F1 0.820 FF / 0.730 FFPE with the validated filter stack).

This repository is a **minimal, quickstart-focused copy**: just what you
need to clone, smoke-test, and run the pipeline on your own data.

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

## How to cite

If you use this pipeline, please cite the article and, for a specific
code version, the archived Zenodo snapshot. Machine-readable metadata is
in [`CITATION.cff`](CITATION.cff) (GitHub renders a "Cite this
repository" button from it automatically).

**Article:**

> Falco ML, de Paula Filho ARP, Ribeiro-Dantas MC, Dalmolin R, Herai RH,
> Rosa-Ribeiro R. nf-TOSCA: a tumor-only somatic variant calling pipeline
> for GDC-compatible and reproducible cancer genomics. Research Square;
> 2026. DOI: [10.21203/rs.3.rs-11382231/v1](https://doi.org/10.21203/rs.3.rs-11382231/v1)

**Software (archived code):**

> Falco ML. nf-TOSCA v1.0.0 [Software]. Zenodo; 2026. DOI:
> [10.5281/zenodo.23424796](https://doi.org/10.5281/zenodo.23424796)

```bibtex
@article{Falco2026nfTOSCA,
  author  = {Falco, Mateus Lucas and de Paula Filho, Altair Rodrigues Pires and Ribeiro-Dantas, Marcel da C{\^a}mara and Dalmolin, Rodrigo and Herai, Roberto Hirochi and Rosa-Ribeiro, Rafaela},
  title   = {nf-TOSCA: a tumor-only somatic variant calling pipeline for {GDC}-compatible and reproducible cancer genomics},
  journal = {Research Square},
  year    = {2026},
  doi     = {10.21203/rs.3.rs-11382231/v1},
  note    = {Preprint, under review at BMC Bioinformatics}
}

@software{Falco2026nfTOSCAv1,
  author    = {Falco, Mateus Lucas},
  title     = {nf-TOSCA},
  year      = {2026},
  publisher = {Zenodo},
  version   = {v1.0.0},
  doi       = {10.5281/zenodo.23424796},
  url       = {https://doi.org/10.5281/zenodo.23424796}
}
```

## Star History

[![Star History Chart](https://api.star-history.com/svg?repos=mateusfalco/nf-tosca&type=Date)](https://star-history.com/#mateusfalco/nf-tosca&Date)

## License

MIT — see [`LICENSE`](LICENSE).
