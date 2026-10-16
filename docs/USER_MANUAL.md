# TOSCA — User Manual

TOSCA is a Nextflow DSL2 pipeline that reproduces the **GDC/TCGA GATK4
Mutect2 tumor-only** somatic variant-calling workflow and extends it with an
annotation/MAF layer for downstream analysis (`maftools`, `TCGAbiolinks`).
Variant calling follows GDC methodology and is validated against the
**SEQC2 HCC1395** truth set; the annotation layer uses a current Ensembl
gene model and `vcf2maf` (see [`gdc-reproducibility.md`](gdc-reproducibility.md)
for the exact boundary).

This manual covers day-to-day use: inputs, references, invocation,
parameters, outputs, and the optional filtering / clinical modes. For the
scientific rationale behind each mode see the companion docs linked
throughout.

---

## Table of contents

1. [Requirements](#1-requirements)
2. [Quick start](#2-quick-start)
3. [Input: the samplesheet](#3-input-the-samplesheet)
4. [Reference data](#4-reference-data)
5. [Running the pipeline](#5-running-the-pipeline)
6. [Pipeline stages](#6-pipeline-stages)
7. [Output layout](#7-output-layout)
8. [The MAF and its extra columns](#8-the-maf-and-its-extra-columns)
9. [Calling and annotation modes](#9-calling-and-annotation-modes)
10. [Optional filtering](#10-optional-filtering)
11. [Clinical / recall-priority mode](#11-clinical--recall-priority-mode)
12. [Building a custom Panel of Normals](#12-building-a-custom-panel-of-normals)
13. [Full parameter reference](#13-full-parameter-reference)
14. [Resuming, caching, and HPC](#14-resuming-caching-and-hpc)
15. [Troubleshooting](#15-troubleshooting)
16. [Validation status](#16-validation-status)

---

## 1. Requirements

| Component | Minimum | Notes |
|---|---|---|
| **Nextflow** | `>= 24.04.0` | Enforced by `manifest.nextflowVersion`. The pipeline uses `process.resourceLimits`. |
| **Container engine** | Docker, Singularity/Apptainer, **or** Conda | Selected with `-profile`. Every process pins an explicit image; nothing is built at runtime. |
| **CPU / RAM** | 8 cores / 16 GB usable | Auto-detected — the per-task ceiling defaults to the box's real cores and RAM. `--max_cpus` / `--max_memory` only to cap *below* the machine (see §5). |
| **Disk** | ~60 GB free for the reference cache, plus working space | The VEP cache alone is ~14 GB extracted. A full-exome run's `work/` can reach 100–250 GB; clean it between runs. |
| **Network** | Outbound HTTPS on the first run | Reference bundles come from GitHub Container Registry (`ghcr.io`) or upstream URLs. Air-gapped: pre-populate `ref_cache/` (see §4). |

No reference files ship in the repo — they are fetched and cached on the
first run.

---

## 2. Quick start

```bash
# 1. Clone
git clone https://github.com/mateusfalco/tosca-pipeline.git
cd tosca-pipeline

# 2. Smoke test (chr21 subsample of real HCC1395 FF reads, ~15–20 min once
#    references are cached; the first run also downloads the references)
nextflow run main.nf -profile docker \
    --input samplesheet_chr21_test.csv \
    --outdir results_chr21_test \
    --tissue_type FF \
    --target_bed data/chr21_test/chr21.bed \
    --max_cpus 10 --max_memory 24.GB

# 3. Your own run
nextflow run main.nf -profile docker \
    --input my_samplesheet.csv \
    --outdir results_patientX \
    --tissue_type FFPE \
    --target_bed my_capture_kit.bed \
    --max_cpus 16 --max_memory 60.GB
```

The final MAF is `results_*/07_maf_annotated/<sample>.maf`.

---

## 3. Input: the samplesheet

A CSV with a header row:

```csv
patient,sample,lane,fastq_1,fastq_2
HCC1395,TUMOR_A,L001,/data/A_S1_L001_R1.fastq.gz,/data/A_S1_L001_R2.fastq.gz
HCC1395,TUMOR_A,L002,/data/A_S1_L002_R1.fastq.gz,/data/A_S1_L002_R2.fastq.gz
HCC1395,TUMOR_B,L001,/data/B_S2.bam,
```

| Column | Meaning |
|---|---|
| `patient` | Free-text, carried for your bookkeeping. Not parsed. |
| `sample` | **Required.** The output identity — `<sample>.maf`, `<sample>.bqsr.cram`, … **Rows sharing a `sample` are the same sample on several lanes** (see below). |
| `lane` | Per-row read-group tag. Optional — blank → auto `L001`, `L002`, … in row order. |
| `fastq_1` | **Required.** A `.fastq.gz` **or** an unaligned `.bam` (→ `biobambam2 bamtofastq`). Existence checked at launch. |
| `fastq_2` | **Required for FASTQ**, leave empty for a BAM row. |

### Multi-lane samples

Give one row per lane, same `sample`. TOSCA aligns each lane separately
(with a per-lane `@RG`), `samtools merge`s them, then runs MarkDuplicates on
the **union** — so cross-lane duplicates are caught (the GDC order:
align-per-read-group → merge → mark duplicates → BQSR). A single-lane sample
is byte-identical to earlier TOSCA versions (the per-lane `@RG` / filename
suffix only kick in when `sample` has >1 row).

### BAM input

Put the `.bam` in `fastq_1`, leave `fastq_2` empty. `biobambam2 bamtofastq`
converts it (all read groups merged) and it re-aligns from there. A BAM row
and FASTQ rows can't be mixed for the same sample.

Notes:
- Use **absolute** paths (or paths resolvable from the launch directory).
- Tumor-only — no normal column, no paired mode in the default workflow.
- Different samples in one sheet run independently and fan out across the
  executor.

---

## 4. Reference data

TOSCA needs the GDC GRCh38 reference (`GRCh38.d1.vd1`), its BWA index, five
GATK resource VCFs (dbSNP, 1000G PoN, gnomAD, `small_exac_common`, Mills),
and a VEP cache. These are resolved **once** and cached under
`--ref_cache_dir` (default `./ref_cache/`), independent of Nextflow's
`work/` directory — a warm rerun re-fetches nothing.

Two acquisition paths, selected with `--refs_source`:

### `--refs_source ghcr` (default)

Pulls three pre-built OCI artifacts from GitHub Container Registry:

| Bundle | Contents | Replaces |
|---|---|---|
| `tosca-ref-genome` | FASTA + `.fai` + `.dict` + BWA index | FASTA download + `bwa index` (~40 min) |
| `tosca-ref-gatk-vcfs` | the 5 sanitized VCFs + `.tbi` | VCF download + chr-filter (~12 min) |
| `tosca-ref-vep` | the extracted VEP cache (one per `--annotation_mode`) | single-stream Ensembl FTP fetch |

Each artifact is chunked into ≤1 GB parts pulled in parallel with per-part
resume and sha256 verification. This is **not** a download-size reduction —
it removes ~55 min of local index-building and replaces slow FTP with a
CDN. The registry and tags are `params.refs_registry` /
`params.refs_*_tag`. See [`reference-bundles.md`](reference-bundles.md).

### `--refs_source url`

Downloads every reference from its upstream URL (`params.fasta_url`,
`params.dbsnp_url`, …) and builds the indexes locally. Use this for:

- air-gapped / firewalled environments where you pre-stage the URLs;
- a custom reference build (override `params.fasta_url` etc.);
- any time GHCR is unreachable.

Output is byte-for-byte equivalent to the `ghcr` path (validated: chr21
MAF identical).

### Pre-populating the cache (air-gapped)

Point `--ref_cache_dir` at a directory that already contains the expected
layout (`fasta/`, `sanitized_vcfs/`, `vep_cache/`, `bwa_index/`, …). Any
subtree already present is used as-is and its build/download step is
skipped. On HPC, point `--ref_cache_dir` at a shared filesystem so all
users and runs share one copy.

---

## 5. Running the pipeline

### Profiles

```
-profile docker        # recommended; every image pulled directly
-profile singularity   # images auto-converted to .sif, cached in --singularity_cache_dir
-profile conda         # per-process conda envs; slowest first run
```

### Resource caps

`--max_cpus` / `--max_memory` **default to auto-detected** — the per-task
ceiling is the box's real core count and RAM (cgroup-aware). A fresh
checkout runs on a laptop or a 96-core node with no flags.

Pass them only to hold a task *below* the machine — a shared server, or a
policy limit:

```bash
--max_cpus 48 --max_memory 252.GB     # cap at ~70% of a big shared box
```

A value above the machine is clamped down, never up. `--max_time`
(default `240.h`) caps the retry-scaled wall clock per process. Every run
also writes `report` / `timeline` / `trace` / `dag` to
`<outdir>/pipeline_info/` — no flags needed.

### Typical invocations

```bash
# Whole-exome, FFPE, current annotation for maftools/TCGAbiolinks
nextflow run main.nf -profile docker \
    --input sheet.csv --outdir out --tissue_type FFPE \
    --target_bed capture.bed \
    --annotation_mode latest \
    --max_cpus 16 --max_memory 60.GB

# Maximum GDC algorithmic parity
nextflow run main.nf -profile docker \
    --input sheet.csv --outdir out --tissue_type FF \
    --target_bed capture.bed \
    --calling_mode strict_gdc --annotation_mode gdc \
    --max_cpus 16 --max_memory 60.GB

# Diagnostic / clinical: never drop a known-actionable variant
nextflow run main.nf -profile docker \
    --input sheet.csv --outdir out --tissue_type FFPE \
    --target_bed panel.bed \
    --clinical \
    --max_cpus 16 --max_memory 60.GB
```

### `--tissue_type`

- `FF` — fresh-frozen. Read-orientation-model filtering (FFPE deamination
  artifact removal) is **off** under `calling_mode=tosca_improved`.
- `FFPE` — enables `LearnReadOrientationModel` + `--ob-priors` in
  `FilterMutectCalls`. Use for any formalin-fixed material.

Under `calling_mode=strict_gdc` the orientation model runs regardless of
tissue type (GDC behaviour).

### `--target_bed`

Restricts **calling and pileup** to the given intervals (a capture kit BED,
or any interval list). Alignment always runs against the full genome.
Strongly recommended for exomes and panels — it bounds runtime and the
interval-scatter count. Omit only for WGS.

---

## 6. Pipeline stages

```
FASTQ
  │  BWA_MEM_SORT              bwa mem  (-M or -T 0 by calling_mode)  → sorted BAM, per lane
  │  SAMTOOLS_MERGE_LANES      merge a sample's lanes (multi-lane only)
  │  PICARD_MARKDUPLICATES     mark duplicates (on the merged sample)
  │  GATK_BASERECALIBRATOR     BQSR table (dbSNP [+ Mills in tosca_improved])
  │  GATK_APPLYBQSR            recalibrated, per interval-shard
  │  SAMTOOLS_MERGE_SORT       merge shards → analysis-ready CRAM
  ▼
CRAM
  │  GATK_MUTECT2              tumor-only, scattered; --panel-of-normals,
  │                            --germline-resource gnomAD, --f1r2-tar-gz,
  │                            -XL <Alu BED> (tosca_improved only)
  │  GATK_MERGEVCFS / MERGEMUTECTSTATS
  │  GATK_GETPILEUPSUMMARIES + GATK_CALCULATECONTAMINATION
  │                            small_exac_common_3, or a ~7M-site gnomAD
  │                            common-SNP resource (--hires_contam); WES:
  │                            intersected with the capture BED
  │  GATK_LEARNREADORIENTATIONMODEL   (FFPE, or always in strict_gdc)
  │  GATK_FILTERMUTECTCALLS    --contamination-table, --ob-priors,
  │                            --log-indel-prior, --f-score-beta
  ▼
raw filtered VCF  →  05_filtered_vcfs/
  │  [opt] LOFREQ_CALL + CONSENSUS_TAG      (--second_caller lofreq)
  │  [opt] PREPARE_HOTSPOTS + HOTSPOT_RESCUE  (--clinical / --hotspot_rescue)
  │  [opt] BCFTOOLS_ANNOTATE (SNB soft-tag)   (--apply_custom_snb / --snb_filter)
  │  BCFTOOLS_POSTFILTER       common-variant mask (default) + optional drops
  │                            + INFO/TOSCA_TIER                 →  05b_masked_vcfs/
  ▼
masked VCF
  │  ENSEMBL_VEP               VEP 116.2 binary, cache 104 or 116   →  06_vep_annotated/
  │  VCF2MAF                   vcf2maf 1.6.21, --retain-info <tags> →  07_maf_annotated/
  │  MULTIQC                                                        →  08_multiqc/
  ▼
<sample>.maf
```

Reference preparation (`PREPARE_REFERENCES`, `FETCH_*_BUNDLE`,
`PREPARE_INTERVALS`) runs up front and is cached.

---

## 7. Output layout

Everything under `--outdir`:

| Directory | Contents |
|---|---|
| `01_bams_normal/` | sorted BAM straight out of `bwa mem` |
| `01_bams_markdup/` | duplicate-marked BAM + metrics |
| `02_bqsr_bams/` | analysis-ready recalibrated CRAM + index |
| `03_mutect2_calls/` | merged raw Mutect2 VCF + merged stats |
| `04_second_caller/` | LoFreq raw VCF — only with `--second_caller lofreq` |
| `05_filtered_vcfs/` | `FilterMutectCalls` output — **always the pre-mask VCF** |
| `05b_masked_vcfs/` | post-mask VCF with `INFO/TOSCA_TIER` — the VCF that goes to VEP |
| `06_vep_annotated/` | VEP-annotated VCF + VEP stats |
| `07_maf_annotated/` | **`<sample>.maf`** — the primary deliverable |
| `08_multiqc/` | aggregate QC report |

Nextflow's own execution report / timeline / trace are written wherever you
point `-with-report` / `-with-timeline` / `-with-trace` (see §14), not under
`--outdir`.

`05_filtered_vcfs/` vs `05b_masked_vcfs/`: the former is exactly what GATK
`FilterMutectCalls` produced; the latter has the common-variant mask (and
any other enabled drops) applied and the tier column added. The MAF is
built from `05b`.

---

## 8. The MAF and its extra columns

The MAF is standard `vcf2maf` output. TOSCA additionally carries selected
`INFO` fields through with `--retain-info` so downstream filtering does not
need the VCF:

| Column(s) | Present when | Meaning |
|---|---|---|
| `TOSCA_TIER` | any post-filter runs (default) | `hotspot` / `pass` / `masked` / `low_conf` / `germline` / `rejected` — see §11 |
| `SNB`, `SNB_MEAN`, `SNB_MAX`, `SNB_NS` | `--apply_custom_snb` or `--snb_filter` | systematic-noise-baseline match + its panel VAF stats |
| `HOTSPOT`, `HOTSPOT_SIG` | `--clinical` or `--hotspot_rescue` | call sits on a curated pathogenic/oncogenic position; `HOTSPOT_SIG` is the source significance string |
| `CONFIRMED`, `CONFIRMED_FILTER` | `--second_caller` | the second caller also made this call (`CONFIRMED_FILTER` = its FILTER) |

`--annotation_mode latest` additionally populates gnomAD v4.1 frequencies,
`MAX_AF`, existing-variant IDs, `MANE_SELECT`, and PubMed IDs in the MAF.

### Which rows are in the MAF

`vcf2maf` converts **every** record in `05b_masked_vcfs/`, so the MAF
carries all Mutect2 candidates, each with its `FILTER` value and (when any
post-filter ran) `TOSCA_TIER`. The calls that survived filtering are
`FILTER == PASS` — that is the set equivalent to a GDC "somatic" MAF, and
what `maftools` / `TCGAbiolinks` expect after their own PASS filter.
Records dropped by the common-variant mask or an SNB / consensus drop are
removed entirely (they are not in `05b`); everything else Mutect2 rejected
is retained with its rejection reason for auditing. Use `FILTER`, or the
`TOSCA_TIER` column, to select the working set.

---

## 9. Calling and annotation modes

### `--calling_mode`

| | `tosca_improved` (default) | `strict_gdc` |
|---|---|---|
| Alignment | `bwa mem -M` | `bwa mem -T 0` |
| Alu repeats | excluded at calling time (`Mutect2 -XL`) | not excluded |
| Indel prior | `FilterMutectCalls --log-indel-prior -13.8155` (= `ln(1e-6)`) | GATK default (`-16.118`) |
| Read-orientation model | FFPE only | every run |
| BQSR known-sites | dbSNP + Mills | dbSNP only |

`tosca_improved` is the **SEQC2-validated** configuration; every change is a
measured improvement (see [`gdc-reproducibility.md`](gdc-reproducibility.md)
"Variant calling — stage by stage"). `strict_gdc` brings the *algorithmic*
levers to GDC DNA-Seq parity — it does **not** change reference-file
versions or add GATK3 co-cleaning. The precision/recall figures in
`validation/` are for `tosca_improved`.

### `--annotation_mode`

| | `gdc` (default) | `latest` |
|---|---|---|
| Ensembl cache | release 104 (GENCODE 38, gnomAD v2.1.1, ClinVar 2021) | release 116 (GENCODE 50, gnomAD v4.1, ClinVar 2025-09, MANE v1.5) |
| VEP flags | `--symbol --biotype --canonical --hgvs --protein --ccds --uniprot --domains --numbers --sift b --polyphen b --variant_class --tsl --xref_refseq --check_existing --pubmed --af --max_af` (since 2026-10-16, see `maf_campos_vazios.md`) | `gdc`'s set `+ --mane --af_gnomade --af_gnomadg --max_af --check_existing --pubmed` |
| Best for | matching the SEQC2 validation / GDC DR45 | a fresh cohort analysed with `maftools` / `TCGAbiolinks` |

**Variant calls are byte-identical between annotation modes** — only the
functional consequence and population annotation differ. The VEP *binary*
is 116.2 in both cases (the 104.3 bioconda env is no longer installable —
see [`vep-version.md`](vep-version.md)); only the *cache* changes.

---

## 10. Optional filtering

All post-`FilterMutectCalls`, all in `BCFTOOLS_POSTFILTER`, all reflected in
`05b_masked_vcfs/` and the MAF, with one exception noted below.
`05_filtered_vcfs/` is always the untouched pre-mask copy.

### Alignment artifact filter — **off for `tosca_improved`, on for `strict_gdc`**

Runs GATK4's `FilterAlignmentArtifacts` right after `FilterMutectCalls` (a
separate step, not part of `BCFTOOLS_POSTFILTER`): realigns each
candidate's supporting reads genome-wide and re-tags mapping artifacts
(pseudogenes, paralogs, low-complexity flanks) Mutect2's own filters miss.
GATK marks this tool **EXPERIMENTAL**.

- `tosca_improved`: **off by default** since 2026-10-04. SEQC2, both
  tissues, full pipeline on/off: a real but small net gain (**+0.09
  F1pt** both FF and FFPE) at the cost of ~3–4 true positives per tissue
  to remove ~9–10 false positives — most of the same artifact-suppression
  ground is already covered by `snb_filter=vaf` (on by default). Not
  worth the EXPERIMENTAL-labeled dependency for that size of gain; opt
  back in with `--filter_alignment_artifacts true`.
- `strict_gdc`: **on by default** since 2026-10-16 — GDC's own CWL
  (`gatk4.2.4.1_mutect2_workflow.cwl`) chains this step unconditionally
  after `FilterMutectCalls`, with no `when` gate, for every run including
  tumor-only. `strict_gdc` exists for algorithmic parity, so it runs this
  regardless of whether it happens to help SEQC2 F1 on this project's own
  benchmark. `--filter_alignment_artifacts false` opts out.

Either mode: an explicit `--filter_alignment_artifacts true`/`false`
overrides that mode's default.

### TLOD cutoff — **on by default** (`tosca_improved`, `TLOD≥7`)

Drops PASS calls with `INFO/TLOD` below this value — a secondary cut on
top of `FilterMutectCalls`' own (more permissive) internal TLOD handling.
Found via an IGV-style manual-curation-checklist review of real TOSCA
output: TLOD's median is ~10x higher in true positives than false
positives among calls already PASS. A full per-tissue curve (`T=5..12`)
found `T=7` is FF's individual optimum and statistically ties FFPE's own
peak (`T=8`, within noise) — a clean single default for both tissues.
SEQC2: FF F1 0.7864→**0.8202** (+3.4pt), FFPE F1 0.7248→**0.7299**
(+0.5pt). `--skip_tlod_filter` opts out; `--tlod_min <N>` overrides either
mode's default (`strict_gdc` has none by default).

### Common-variant mask — **on by default**

Drops PASS calls with gnomAD `INFO/POPAF < 2` (population allele frequency
> 1% — almost all germline leakage in tumor-only). Mutect2 already computed
`POPAF` from the gnomAD germline resource, so this adds no data and no
runtime. SEQC2 FF: **−170 false positives, 0 true positives lost, SNV
F1 +2.9 pt**. This is GDC's own `common_in_exac` post-mask.

Disable with `--skip_common_variant_filter`.

### gnomAD v4.1 joint mask — **on by default** (`tosca_improved`)

Mutect2's own `--germline-resource` is still the Broad's 2017
`af-only-gnomad` snapshot (~gnomAD v2 era, ~5–10× fewer samples than today,
lifted over from hg19) — replacing it outright was tried and made things
**worse**, not better (see "Why not just swap the resource?" below). What
*does* help: adding gnomAD v4.1's much larger, more diverse **joint**
(exomes+genomes) release as a second, independent opinion layered on top,
after Mutect2's own calling and filtering are already done. If a call is
PASS *and* the 2017 resource missed it *and* gnomAD v4.1 joint says it's
common (`INFO/GNOMAD4_AF > 0.01`), it gets dropped. Because this can only
ever catch calls the first resource missed, it cannot lose a true positive
by construction — confirmed empirically: TP and recall came back
**byte-identical** to no-mask on both tissues, the entire gain was fewer
false positives.

SEQC2, `tosca_improved`, both tissues, otherwise-identical pipeline:

| tissue | false positives removed | true positives lost | SNV F1 |
|---|---|---|---|
| FF   | 454 → 398 (−56)  | 0 | 0.7746 → **0.7873** (+1.27 pt) |
| FFPE | 338 → 280 (−58)  | 0 | 0.7122 → **0.7257** (+1.35 pt) |

This is why it's on by default for `tosca_improved` (never for
`strict_gdc` — that mode's whole point is matching GDC's actual production
pipeline vintage, which never saw gnomAD v4 either): the ablation
methodology this project holds every other lever to (isolate → per-call
TP/FP-label against SEQC2 truth → confirm on the real pipeline → confirm
on *both* tissues independently) came back clean on all four counts, with
no failure mode found in either tissue.

**Caveat — this default has a local-file dependency the others don't.**
The gnomAD v4.1 joint AF-only VCF (~736M sites, ~8 GB) is built locally by
[`../scripts/build_gnomad_v4_resource.sh`](../scripts/build_gnomad_v4_resource.sh)
(`--release joint --filter-mode ac0-exclude`) — a multi-hour-to-multi-day
one-time download/build (gnomAD ships it per-chromosome, no single
pre-built URL), and it is **not yet** auto-fetched as a GHCR bundle the way
the genome/GATK-VCFs/VEP references are (see
[§4](#4-reference-data)). The default only activates when
`${params.ref_cache_dir}/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz`
already exists on disk; a fresh clone or a different machine without that
file silently runs `tosca_improved` exactly as before this change (mask
off, same F1 as always) rather than erroring. Build it once, and every
run on that machine picks it up automatically from then on.

Override with an explicit `--gnomad_v4_mask <path>` (any other resource, or
a rebuilt file), tune the cutoff with `--gnomad_v4_mask_af` (default
`0.01`), or turn it off entirely — even when the file is present — with
`--skip_gnomad_v4_mask`.

**Why not just swap the resource?** `--gnomad_v4_local` replaces Mutect2's
*own* `--germline-resource` outright instead of adding a second opinion
after the fact. Tried against both the gnomAD v4.1 "exomes" release and
the "joint" release described above — both **regress hard** (exomes: SNV
F1 0.77 → 0.35; joint: 0.77 → 0.49, worse despite far more sites). Whatever
makes the 2017 resource's population-AF values a good fit for Mutect2's
own statistical model, gnomAD v4's don't share it — more coverage doesn't
fix a calibration mismatch. Full writeup:
[`next-accuracy-frontiers-2026-09.md`](next-accuracy-frontiers-2026-09.md)
§2b/§2c. Kept in the codebase for completeness only — don't use it.

### Systematic-noise baseline (SNB)

Soft-tags calls that allele-match the Illumina DRAGEN **systematic-noise
baseline** panel, adding the `SNB*` columns. **On by default under
`tosca_improved`**, in `--snb_filter vaf` mode (tag + drop, see below);
`strict_gdc` leaves it off. `--apply_custom_snb` forces the tag to run on
its own (e.g. to get annotation-only on `strict_gdc`, or alongside
`--skip_snb_filter` to keep tagging without the default drop on
`tosca_improved`).

`--assay_condition wes|ffpe` selects which panel to pull. **Default:
follows `--tissue_type`** (`FF`→`wes`, `FFPE`→`ffpe` — the baselines the
SEQC2 validation actually scored against for each tissue); pass it
explicitly only to override. Before 2026-10-16 this always defaulted to
`'ffpe'` regardless of tissue type.

`--snb_filter` controls the drop (and implies the tag — you do not also
need `--apply_custom_snb`):

- `--snb_filter vaf` (**default under `tosca_improved`**) — drop only
  matches whose tumor `AF ≤ SNB_MAX` (SEQC2 F1 **+0.4 pt** — marginal; the
  common-variant mask above is the larger lever for the same goal).
  `--skip_snb_filter` turns this off (tag-only, if `--apply_custom_snb` is
  also given; otherwise the whole step is skipped).
- `--snb_filter all` — drop every match (SEQC2 F1 **−1.8 pt** — destroys
  true positives; provided for completeness, **not recommended**).

Provenance and the full ablation:
[`systematic-noise-baseline.md`](systematic-noise-baseline.md).

### Second caller / consensus

`--second_caller lofreq` runs LoFreq (an independent Poisson-binomial SNV
caller) on the post-BQSR CRAM and tags every Mutect2 call LoFreq also makes
with `INFO/CONFIRMED` → MAF. Annotation only by itself.

`--consensus_filter` additionally drops unconfirmed SNV PASS calls, so the
output becomes the `Mutect2 ∩ LoFreq` consensus. SEQC2 FF: **F1 +0.9 pt but
−8.6 recall pt** (loses 143 real SNVs for +7.4 precision points). A
high-precision option for actionable-variant reporting — **not** a
`tosca_improved` default. See [`../validation/consensus/`](../validation/consensus/README.md).

---

## 11. Clinical / recall-priority mode

For tumor-only diagnostic use, where a missed variant is worse than a
reviewable false one. `--clinical` turns on three levers at once (each also
settable alone):

| Lever | Effect |
|---|---|
| `--hotspot_rescue` | Any Mutect2 candidate (PASS **or not**) at a curated pathogenic/oncogenic position is force-kept, tagged `INFO/HOTSPOT` (+ `HOTSPOT_SIG`), sent to the MAF, and made immune to every post-filter drop. Default source: **ClinVar** Pathogenic / Likely_pathogenic + Oncogenic / Likely_oncogenic, GRCh38 (~350k positions, `storeDir`-cached). Override with `--hotspot_vcf <vcf>` (cancerhotspots.org, COSMIC CMC, a panel hotspot list). You never lose a BRAF V600E / KRAS G12C / EGFR L858R. |
| `--report_all_tiers` | The MAF gets `INFO/TOSCA_TIER` on **every** candidate; nothing is dropped. |
| `--f_score_beta 1.5` | `FilterMutectCalls` weights recall 1.5× over precision when choosing its threshold (GATK default 1.0). SEQC2 FF: SNV recall 83.2 → 83.8 %, +11 TP at +156 FP — the one measurable recall lever, but modest and FP-costly. |

### `TOSCA_TIER` values

| Tier | Meaning | In clinical review set? |
|---|---|---|
| `hotspot` | on a curated pathogenic/oncogenic position | ✅ |
| `pass` | `FILTER=PASS`, survived the masks | ✅ |
| `low_conf` | rejected by **exactly one** soft reason (`weak_evidence` / `clustered_events` / `haplotype`) — one borderline step from PASS | ✅ |
| `masked` | `FILTER=PASS` but common/SNB — kept for visibility under `--report_all_tiers` | review case-by-case |
| `germline` | rejected as germline — its own bucket so a targeted lookup of a suspected somatic hit can still find it | targeted lookup only |
| `rejected` | hard artifact, or multiple rejection reasons | ❌ |

On the SEQC2 HCC1395 cell line the clinical levers do **not** move the
recall number — HCC1395's passenger mutations are not ClinVar-pathogenic,
so the hotspot net has nothing to catch here. The value is the safety net
for a real patient's actionable variant, which this validation sample
cannot exercise. See [`../validation/clinical/`](../validation/clinical/README.md).

---

## 12. Building a custom Panel of Normals

Opt-in, never part of a calling run:

```bash
nextflow run main.nf -profile docker \
    --mode build_pon \
    --normals_samplesheet normals.csv \
    --target_bed capture.bed \
    --pon_outdir my_pon \
    --max_cpus 16 --max_memory 60.GB
```

`normals.csv` uses the **same 5-column format** as `--input`, one row per
normal sample. The workflow runs GATK's own PoN recipe (per-sample Mutect2
in PoN mode → `GenomicsDBImport` → `CreateSomaticPanelOfNormals`) and
writes `my_pon/pon.vcf.gz`.

To then call against it, pass it to a normal run with `--pon_local`:

```bash
nextflow run main.nf -profile docker \
    --input sheet.csv --outdir out --tissue_type FF \
    --pon_local my_pon/pon.vcf.gz \
    --max_cpus 16 --max_memory 60.GB
```

`--pon_local` is canonicalized and cached separately, so the default 1000G
PoN's cache is never clobbered. Design notes:
[`../validation/docs/METHODOLOGY.md`](../validation/docs/METHODOLOGY.md)
"Panel of Normals". Note: a SEQC2-matched custom PoN was tested and found
**net worse** than the default 1000G PoN — a custom PoN is only worth it
when you have hundreds of matched normals.

---

## 13. Full parameter reference

### Core

| Parameter | Default | Description |
|---|---|---|
| `--input` | — | Samplesheet CSV (required). |
| `--outdir` | `./results` | Output directory. |
| `--tissue_type` | `FFPE` | `FF` or `FFPE`; `FFPE` enables the read-orientation model. |
| `--target_bed` | `false` | Restrict calling/pileup to these intervals. |
| `--pon_local` | `null` | Local bgzipped PoN VCF to use instead of the default 1000G PoN. |
| `--max_cpus` | auto (all cores) | Per-task CPU ceiling. Set only to cap below the machine. |
| `--max_memory` | auto (system RAM) | Per-task memory ceiling. Set only to cap below the machine. |
| `--max_time` | `240.h` | Per-process wall-clock ceiling. |

### Modes

| Parameter | Default | Description |
|---|---|---|
| `--calling_mode` | `tosca_improved` | `tosca_improved` (SEQC2-validated) or `strict_gdc` (GDC parity). |
| `--annotation_mode` | `gdc` | `gdc` (Ensembl 104) or `latest` (Ensembl 116 + rich flags). |
| `--refs_source` | `ghcr` | `ghcr` (pre-built bundles) or `url` (download + build). |
| `--mode` | `somatic_calling` | Set to `build_pon` for the PoN builder. |
| `--hires_contam` | `false` | Contamination estimate uses a ~7M-site gnomAD-derived common-SNP resource instead of `small_exac_common_3` (~59k). For targeted panels — the default is too sparse there. `--hires_contam_af_min` / `--hires_contam_af_max` (0.05 / 0.95) bound the AF window. |

### Filtering

| Parameter | Default | Description |
|---|---|---|
| `--skip_common_variant_filter` | `false` | Disable the default gnomAD `POPAF<2` mask. |
| `--gnomad_v4_mask` | `null` (calling_mode-resolved) | Path to a gnomAD v4.1 joint AF-only VCF used as a supplementary post-hoc mask. Auto-enabled under `tosca_improved` when `ref_cache/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz` exists locally; pass a path to override, `null` has no effect once the file exists (use `--skip_gnomad_v4_mask` to disable). Never active under `strict_gdc`. See §10. |
| `--gnomad_v4_mask_af` | `0.01` | AF cutoff for the mask above (`INFO/GNOMAD4_AF > `). |
| `--skip_gnomad_v4_mask` | `false` | Disable the `tosca_improved` gnomAD v4 mask default even when the resource file is present. |
| `--gnomad_v4_local` | `null` | Local gnomAD v4.1 resource to use **instead of** the default 2017 germline-resource (the internal swap). Closed negative on every release tried — not recommended, see §10. |
| `--apply_custom_snb` | `false` | Force the SNB tag to run on its own (e.g. annotation-only on `strict_gdc`, or alongside `--skip_snb_filter` on `tosca_improved`). Not needed under the `tosca_improved` default, which already tags+drops. |
| `--snb_filter` | `null` (calling_mode-resolved: `vaf` under `tosca_improved`, `null`/off under `strict_gdc`) | `vaf` or `all` — also drop SNB matches. Implies the tag. `--skip_snb_filter` opts out. |
| `--assay_condition` | *(follows `--tissue_type`)* | `ffpe` or `wes` — which SNB panel to pull; default `wes` for `FF`, `ffpe` for `FFPE`. |
| `--second_caller` | `null` | `lofreq` — run LoFreq and tag `INFO/CONFIRMED`. |
| `--consensus_filter` | `false` | Drop unconfirmed SNV PASS calls (requires `--second_caller`). |

### Clinical

| Parameter | Default | Description |
|---|---|---|
| `--clinical` | `false` | Preset: `--hotspot_rescue` + `--report_all_tiers` + `--f_score_beta 1.5`. |
| `--hotspot_rescue` | `false` | Force-keep + tag candidates at curated pathogenic/oncogenic positions. |
| `--hotspot_vcf` | `null` | Override the hotspot source (default: ClinVar P/LP + Oncogenic). |
| `--report_all_tiers` | `false` | Emit every candidate to the MAF with `INFO/TOSCA_TIER`. |
| `--f_score_beta` | `1.0` | `FilterMutectCalls --f-score-beta` (>1 favours recall). |

### References and cache

| Parameter | Default | Description |
|---|---|---|
| `--ref_cache_dir` | `./ref_cache` | Persistent reference cache (share across runs / users). |
| `--refs_registry` | `ghcr.io/mateusfalco` | OCI registry for the bundles. |
| `--refs_genome_tag` / `--refs_vcfs_tag` / `--refs_vep_gdc_tag` / `--refs_vep_latest_tag` | see `nextflow.config` | Bundle tags. |
| `--fetch_parallelism` | `3` | Concurrent part-streams per bundle (total = 3×). |
| `--fasta_url`, `--dbsnp_url`, `--pon_url`, `--gnomad_url`, `--contam_url`, `--mills_url` | GDC / GATK best-practices URLs | Upstream reference URLs (used with `--refs_source url`). |
| `--fai` / `--dict` / `--bwa_index` | `null` | Explicit index overrides (take precedence over the bundle). |
| `--clinvar_url` | NCBI ClinVar GRCh38 | Hotspot source when `--hotspot_rescue` and no `--hotspot_vcf`. |

### Scatter / gather

| Parameter | Default | Description |
|---|---|---|
| `--scatter_count` | `null` (auto) | Interval shards for Mutect2 / BQSR. Auto = `min(max_cpus/2, region_bp / scatter_min_shard_mb)`. |
| `--scatter_min_shard_mb` | `10` | Do not split a region into shards smaller than this. |

Run `nextflow run main.nf --help` for the in-terminal summary.

---

## 14. Resuming, caching, and HPC

- **`-resume`** — re-uses every process whose inputs are unchanged. Safe
  and recommended. Note: reference bundles and the VEP cache are
  `storeDir`-cached under `--ref_cache_dir`, so they survive even a
  `work/` wipe.
- **`work/` cleanup** — delete `work/` (or use `nextflow clean`) between
  unrelated runs. A full-exome run's `work/` can be 100–250 GB.
- **`/tmp`** — if `/tmp` is a small tmpfs, point Nextflow's scratch onto
  real disk with `-work-dir /path/on/disk/work`.
- **HPC** — add an executor profile (SLURM/PBS/…) in your own config,
  point `--ref_cache_dir` and `--singularity_cache_dir` at shared storage,
  and raise `--scatter_count` and `--max_cpus` to the node size. TOSCA
  ships only `docker` / `singularity` / `conda` engine profiles, not a
  scheduler profile.
- **Provenance** — add `-with-report report.html -with-timeline
  timeline.html -with-trace trace.txt` for per-process timing and a
  reproducibility record.

---

## 15. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `Process requirement exceeds available memory` (or CPUs) at launch | Should not happen — resources auto-detect. If it does, you passed `--max_cpus`/`--max_memory` above the machine, or the cgroup limit is lower than the host; drop the flags or lower them. |
| First run hangs for a long time before any alignment | Cold reference fetch (genome + VCFs + ~14 GB VEP cache). Subsequent runs skip it. Watch `--ref_cache_dir` fill. |
| `oras` / bundle pull fails or stalls | Transient GHCR/CDN issue. Re-run with `-resume` (per-part resume), lower `--fetch_parallelism`, or switch to `--refs_source url`. |
| Disk fills mid-run | `work/` growth. Clean old `work/` dirs; keep `--ref_cache_dir` on a roomy filesystem. |
| MAF has more rows than expected | The MAF carries every Mutect2 candidate with its `FILTER`. Filter to `FILTER == PASS` (or use `TOSCA_TIER`) for the working set — see §8. |
| VEP step fails on a conda profile | The `ensembl-vep=104.3` env is unsatisfiable; use `-profile docker`/`singularity` (see [`vep-version.md`](vep-version.md)). |
| `-resume` re-runs alignment unexpectedly | A changed samplesheet path, container tag, or `calling_mode` invalidates the cache. Check `.nextflow.log`. |
| Want exact GDC numbers | `--calling_mode strict_gdc --annotation_mode gdc`; see [`gdc-reproducibility.md`](gdc-reproducibility.md) for what still differs (reference builds, GATK3 co-cleaning, post-MAF masks). |

---

## 16. Validation status

Calling is validated against the SEQC2 HCC1395 truth set (`som.py`,
stratified). Headline figures (`calling_mode=tosca_improved`,
`annotation_mode=gdc`, SNV, PASS, every `tosca_improved` default on
including the gnomAD v4 joint mask and `--tlod_min 7` — see §10;
`FilterAlignmentArtifacts` off by default since 2026-10-04, see §10's
note):

| Metric | FF | FFPE |
|---|---|---|
| SNV recall | 79.0 % | 66.4 % |
| SNV precision | 85.3 % | 81.1 % |
| SNV F1 | **0.8202** | **0.7299** |

The **tumor-only single-caller recall ceiling** on this truth set is
~84 % SNV / ~68 % indel. Most additional levers tested (custom PoN, SNB
drop, a learned post-filter, two-caller consensus, hotspot rescue,
`f_score_beta`) either do not move recall or move it a little at a real
false-positive cost. The gnomAD v4.1 joint mask (§10) is the exception —
a real, zero-recall-cost F1 gain on both tissues — which is why it, alone
among these, is on by default. See [`../validation/`](../validation/) and
[`gdc-reproducibility.md`](gdc-reproducibility.md).

Full methodology: [`../validation/docs/METHODOLOGY.md`](../validation/docs/METHODOLOGY.md).

**How does this compare to other pipelines?**
[`pipeline-comparison-sarek-2026-10.md`](pipeline-comparison-sarek-2026-10.md)
runs [nf-core/sarek](https://nf-co.re/sarek) (stock tumor-only Mutect2,
current GATK) against the same truth set, same BED, same scoring — TOSCA
wins on both tissues (+0.071 F1pt FF, +0.109 FFPE), with the gap widest
exactly where TOSCA's FFPE-specific levers target a known artifact.
