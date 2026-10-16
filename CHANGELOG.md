# Changelog

## 1.1.3 — 2026-10-16

GDC tumor-only pipeline gap analysis (re-examined GDC's own documented
DNA-Seq pipeline against TOSCA's current implementation) found one real
`strict_gdc` completeness gap, adopted, plus one parameter tried on both
`calling_mode`s and reverted on both. No `tosca_improved` default changes;
headline SEQC2 numbers unaffected.

- **Changed, `strict_gdc` only**: `FilterAlignmentArtifacts` now runs
  **unconditionally by default**, matching GDC's own CWL
  (`gatk4.2.4.1_mutect2_workflow.cwl`), which chains this step after
  `FilterMutectCalls` with no `when` gate for every run including
  tumor-only. `strict_gdc` exists for algorithmic parity, so it now does
  too. `tosca_improved` is unaffected (stays off by default, unchanged
  since 1.1.0). `--filter_alignment_artifacts false` opts `strict_gdc` back
  out. Chr21-validated (FAA completed, correctly tagged some records
  `FILTER=alignment`, no PASS regression).
- **Tried on both `calling_mode`s, reverted on both — not adopted
  anywhere, parameter kept as an explicit override**:
  `--af-of-alleles-not-in-resource` (Mutect2's prior for a candidate
  allele not already in `--germline-resource`). GDC's own documented
  pipeline sets `2.5e-06`; GATK's own auto-compute default (flag omitted)
  resolves to ~`5e-8`. Tried for `tosca_improved`: collides with its own
  `popaf_threshold=6` default (the single biggest SEQC2 lever) by moving
  the novel-allele POPAF sentinel below that threshold —
  `BCFTOOLS_POSTFILTER` then masks every novel somatic candidate as
  germline (chr21: PASS 171→1). Tried instead for `strict_gdc`
  (`popaf_threshold=2` rules out that same mechanism) — reverted anyway:
  `FilterMutectCalls`' own `INFO/GERMQ` collapsed to `1` on every
  candidate regardless, a separate, more fundamental issue happening
  before any TOSCA-specific masking runs. Most likely a chr21-scale
  small-sample artifact (unconfirmed at full-exome scale — GDC's own
  production pipeline evidently doesn't hit this). See
  [`docs/gdc-reproducibility.md`](docs/gdc-reproducibility.md) note 5d for
  the full writeup, including a real, narrower-gap future direction
  (retune `popaf_threshold` into `(4.61, 5.6)`) for a proper SEQC2
  re-validation — not attempted here, flagged for a future session.
- **Fixed**: a stale `docs/USER_MANUAL.md` line still describing `gdc`
  mode's VEP flags as "minimal", left over from the 1.1.1
  annotation-completeness fix.

## 1.1.2 — 2026-10-16

- **Fixed**: `--assay_condition` (which SNB noise-baseline panel to pull)
  always defaulted to the literal `'ffpe'`, independent of
  `--tissue_type` — so a plain `--tissue_type FF` run silently applied the
  FFPE-specific artifact baseline instead of the WES baseline the SEQC2
  validation actually scores FF against. Now defaults to follow
  `--tissue_type` (`FF`→`wes`, `FFPE`→`ffpe`); an explicit
  `--assay_condition` still overrides either way.
- **Fixed, more consequential**: `FETCH_OSF_FILE`'s shared `storeDir`
  (one cache directory for the Alu/WES-SNB/FFPE-SNB downloads) emitted its
  `vcf_tbi` output via a glob (`*.vcf.gz`) instead of the exact requested
  filename — so once both SNB baseline files existed in that shared cache
  (true on this project's own box since 2026-09-07/09-11), **every**
  SNB-tagging run picked up both baselines together regardless of which
  single one `--assay_condition` requested. Confirmed on chr21: 33 real
  matches for the WES baseline alone vs. 76 once the un-requested FFPE
  baseline leaked in. Fixed by emitting the exact filenames. On chr21 the
  final masked/PASS/MAF signature was unaffected (the ~43 spurious matches
  were already caught by another mask criterion), so this specific test's
  byte-for-byte baseline didn't need updating — but this was **not**
  checked against the full-genome HCC1395 SEQC2 runs this project's
  published headline numbers come from, all of which ran after
  2026-09-11 and could have silently scored under the unintended
  WES+FFPE union rather than the single documented baseline. SNB's own
  isolated contribution is independently documented as small (+0.3–0.4
  F1pt), which bounds how large any resulting discrepancy can be. Not
  re-validated at full scale as part of this fix.

## 1.1.1 — 2026-10-16

Real-cohort bug fixes (triggered by a collaborator's `ca_mama` cohort run)
plus a full pre-push pipeline review. No calling-accuracy change on
`FILTER=PASS` calls — every fix below was validated on chr21 with the
PASS variant-position md5 unchanged, so none of the published SEQC2
F1/precision/recall numbers are affected. `all.maf`'s row count and
annotation completeness *do* change (see below) — that's the point of two
of these fixes, not a regression.

- **Fixed**: `VCF2MAF` silently produced no MAF at all for every sample but
  the first in a multi-sample cohort run, no error — `ch_vcf2maf_dict`
  (`workflows/tosca.nf`) was a queue channel instead of a value channel.
- **Fixed**: in default `annotation_mode=gdc`, the MAF shipped with
  `HGVSc/HGVSp/HGVSp_Short`, `Existing_variation`, `SIFT`, `PolyPhen`,
  `CCDS/ENSP/SWISSPROT/UNIPARC/RefSeq`, `DOMAINS`, `AF`/`*_AF`,
  `VARIANT_CLASS`, `TSL` present in the header but entirely empty, and
  `dbSNP_RS` read `"novel"` on every row — VEP ran with only `--symbol
  --biotype --canonical` and `VCF2MAF` runs `--inhibit-vep`. Added the
  missing, Consequence/transcript-picking-neutral VEP flags. `GNOMAD4_AF`
  (present in the VCF since the gnomAD v4 mask) also never reached the MAF
  — now conditionally retained.
- **Fixed**: `BCFTOOLS_POSTFILTER` *removed* (`bcftools view -e`) PASS
  calls matching a mask term (POPAF/SNB/gnomAD v4/TLOD/consensus/ClinVar)
  instead of soft-filtering them — they vanished from the masked VCF and
  from every downstream MAF, including `all.maf`. On a real cohort this
  destroyed real germline signal: rare germline variants present in gnomAD
  with no other record of them, and common germline variants useful for
  allelic-imbalance analysis. Now tags a matching record `FILTER=
  TOSCA_MASK` instead (`bcftools filter -s TOSCA_MASK -m+`) — every record
  survives. The companion `TOSCA_TIER` tagging script also had its own
  latent, stale re-derivation of the mask logic (hardcoded `POPAF<2`
  instead of the real, `calling_mode`-resolved threshold, and missing
  gnomAD v4/TLOD/consensus/ClinVar criteria entirely); fixed by reading the
  FILTER value `bcftools filter` had just set, rather than re-deriving it.
- **Fixed**: `GATK_FILTERALIGNMENTARTIFACTS` and `CONSENSUS_TAG` each took
  two independent per-sample queue channels as separate process inputs
  with no explicit `.join()` — Nextflow pairs multiple queue-channel
  inputs positionally (arrival order), not by sample. In a multi-sample
  cohort where the two upstream chains (Mutect2 chain vs. preprocessing,
  or vs. LoFreq) finish per-sample in different relative order, this could
  silently realign/tag the wrong sample's data. Both are opt-in
  (`--filter_alignment_artifacts true` / `--second_caller lofreq`); the
  default config never exercised this. Fixed with explicit `.join()` +
  `multiMap()`.
- **Fixed**: GATK's own default for `FilterAlignmentArtifacts` silently
  drops every already-non-PASS record from its output VCF — confirmed
  empirically (a 484-total/171-PASS input became a 171-total output).
  Whenever `--filter_alignment_artifacts true` is enabled, this undid the
  `BCFTOOLS_POSTFILTER` fix above one step upstream. Fixed with GATK's own
  `--dont-skip-filtered-variants true`; re-validated that the PASS subset
  (and therefore every SEQC2-validated FAA number) is unaffected.
- **Fixed**: `VCF2MAF`'s `--retain-info` only kept `INFO/TOSCA_TIER` under
  certain flag combinations, but `BCFTOOLS_POSTFILTER` always writes it
  unconditionally now — e.g. `--skip_common_variant_filter` alone silently
  dropped a column the VCF always has. Now always retained.
- **Fixed**: `PREPARE_TARGET_BED`'s chr1-22/X/Y/M canonicalization filter
  silently dropped every line of a BED using a different chromosome-naming
  convention (e.g. `1` instead of `chr1`, a common third-party capture-kit
  convention), with no count or error — a collaborator supplying one got a
  "successful" run calling almost nothing. Added a kept/dropped count and
  a hard fail if the sanitized BED ends up empty.
- **Fixed**: added enum validation for `tissue_type`/`annotation_mode`/
  `refs_source` (`calling_mode`/`snb_filter`/`second_caller` already had
  it) — a typo in any of these three previously fell through silently.
- **Fixed**: `GATK_MUTECT2_PON` was missing a resource `label` (every
  sibling GATK4 module has one) — opt-in `--mode build_pon` path only.

Infrastructure/reproducibility audit (2026-10-06) — no calling-accuracy
changes, no headline numbers affected.

- **Fixed**: all six `refs_*_tag` GHCR reference-bundle parameters and
  `fetch_container` were pinned to a tag only (`owner/name:tag`), which is
  not guaranteed immutable — the same tag can be repointed at different
  content on the registry without error. Now pinned to `tag@sha256:<digest>`
  (resolved via `oras resolve` on 2026-10-07), so the exact bytes pulled are
  frozen independently of the tag's mutability. `FETCH_REF_BUNDLE`'s repo-name
  parsing (`modules/local/custom/fetch_ref_bundle/main.nf`) used `${x%:*}`
  (strip from the *last* `:`), which mis-parsed a digest-suffixed reference
  because the digest itself contains a `:`; fixed to `${x%%:*}` (strip from
  the *first* `:`), verified against both tag-only and tag+digest references.
  See `docs/reference-bundles.md` for the re-resolution procedure next time a
  bundle is rebuilt under the same tag.
- **Fixed**: `--gnomad_v4_mask false`/`true` silently resolved to "use a
  file literally named false/true" (same CLI-string-is-truthy class as the
  `--filter_alignment_artifacts` bug fixed in 1.1.0), surfacing only as a
  confusing `checkIfExists` failure deep in reference prep. Now fails fast
  at startup with a clear message pointing to `--skip_gnomad_v4_mask`.
- **Fixed**: `SANITIZE_LOCAL_PON` and `PREPARE_HOTSPOTS` had the same
  `storeDir`-caches-on-fixed-output-filename trap already found and fixed
  once for `SANITIZE_LOCAL_GNOMAD_V4` (2026-09-20) — switching
  `--pon_local` or `--hotspot_vcf` to a different file across runs sharing
  the same `ref_cache_dir` silently reused the previous run's stale
  sanitized output instead of reprocessing the new file. Both now key
  their cache off the source path string, same fix pattern.
- **Replaced**: the `mlfalco/nexus-6-tosca:latest` Docker Hub image (no
  Dockerfile ever committed to this repo, unpinned `:latest` tag) with
  `ghcr.io/mateusfalco/tosca-ref-tools:1` — same package set
  (aria2/wget/gawk/tar), explicit version, Dockerfile + CI build workflow
  committed (`containers/ref-tools/`), matching the project's existing
  `tosca-fetch`/`tosca-bwa-samtools` convention. Used by
  `FETCH_GATK_VCFS`, `FETCH_OSF`, `PREPARE_FASTA`, `PREPARE_VEP_CACHE`,
  `PREPARE_TARGET_BED`.
- **Found, not yet fixed (needs a one-time manual step)**:
  `tosca-bwa-samtools` (confirmed) and the new `tosca-ref-tools` (expected,
  same as every fresh GHCR package) are private — anonymous
  `docker pull`/`-profile docker`/`-profile singularity` fails on a fresh
  machine with no cached image/credentials. Every other GHCR package this
  pipeline depends on is already public. The GitHub REST API's visibility-
  change endpoint 404s for this account even on an already-public package
  (confirmed by testing against `tosca-fetch`), so this has to be done via
  the web UI: GitHub → Packages → `<package>` → Package settings → Change
  visibility → Public, once per package.
- **Noted, not changed**: `PREPARE_CONTAM_RESOURCE` (`--hires_contam`,
  opt-in) pins `bcftools=1.19` while every other module uses `1.24` — an
  unnecessary inconsistency, but it only filters a germline-AF resource by
  range (no variant calling, no `strict_gdc`-parity-critical path), so
  left as-is rather than fixed for its own sake.

## 1.1.0 — 2026-10-05

Headline (SNV, PASS, `calling_mode=tosca_improved`, `annotation_mode=gdc`),
up from 1.0.0's F1 0.7873 (FF) / 0.7257 (FFPE): **F1 0.8202 (FF) / 0.7299
(FFPE)**.

- **Changed default**: `FilterAlignmentArtifacts` is now **off** by default
  for both `calling_mode`s (was on for `tosca_improved`). A direct,
  full-pipeline on/off A/B test (not the narrower isolated estimate used
  for the original 2026-09-12 promotion) found it costs ~3–4 true
  positives per tissue to remove ~9–10 false positives — real and
  consistent on both tissues (+0.09 F1pt each) but small, and most of the
  same artifact-suppression ground is already covered by `snb_filter=vaf`
  (also default). Combined with GATK's own EXPERIMENTAL label on the
  tool, not worth keeping on by default for that size of gain. Headline
  `tosca_improved` numbers move to **F1 0.7864 FF / 0.7248 FFPE**
  (previously 0.7873/0.7257). Opt back in with
  `--filter_alignment_artifacts true`. See
  [`docs/gdc-reproducibility.md`](docs/gdc-reproducibility.md)'s
  2026-10-04 superseded note and
  [`docs/next-accuracy-frontiers-2026-09.md`](docs/next-accuracy-frontiers-2026-09.md)
  §6 item 3.
- **Added, promoted to a `tosca_improved` default**: `--tlod_min` — a
  secondary `INFO/TLOD` cutoff on top of `FilterMutectCalls`' own
  handling, in `BCFTOOLS_POSTFILTER`. Previously only a documented manual
  `bcftools` recipe; now a real, calling_mode-resolved pipeline parameter.
  A full per-tissue curve (`T=5..12`) refined the originally-documented
  single-point `T=8` estimate to **`T=7`** — FF's actual optimum, and a
  statistical tie with FFPE's own peak. `tosca_improved` headline numbers
  move to **F1 0.8202 FF / 0.7299 FFPE**. `--skip_tlod_filter` opts out;
  `--tlod_min <N>` overrides either mode's default. See
  [`docs/mutect2-rescue-filter-igv-review-2026-09.md`](docs/mutect2-rescue-filter-igv-review-2026-09.md)
  and
  [`docs/next-accuracy-frontiers-2026-09.md`](docs/next-accuracy-frontiers-2026-09.md)
  §6 item 2 for the full curve.
- **Fixed**: `--filter_alignment_artifacts false` (and any other
  `null`-defaulted boolean param passed `false` on the CLI) silently did
  nothing — Nextflow hands the CLI parser's `false` to such a param as the
  **String** `"false"`, which is truthy in Groovy, so a bare
  `params.x != null ? params.x : ...` resolver returned it as-is and every
  `if (...)` check downstream treated it as true. Fixed in `main.nf`,
  `workflows/tosca.nf`, and `subworkflows/local/prepare_references.nf` by
  comparing `.toString() == 'false'` instead. No previously-published
  result was affected (this escape hatch had never actually been invoked
  via the CLI before it was fixed).
- **Fixed**: `tosca-ref-bwa-img` (the GHCR bundle for the BWA-mem index
  image `FilterAlignmentArtifacts` needs) was referenced in
  `params.refs_bwa_img_tag` but had never actually been published —
  confirmed via unauthenticated `docker manifest inspect`. Under the
  default `refs_source=ghcr` + `tosca_improved`, this silently hard-failed
  every fresh collaborator run. Now built and published, **and**
  `FETCH_BWA_IMG_BUNDLE` falls back to a local `GATK_BWAMEMINDEXIMAGECREATOR`
  build if the bundle is ever missing/private/unreachable again, instead of
  killing the run. See [`docs/reference-bundles.md`](docs/reference-bundles.md).
- **Added**: `--gnomad_v4_mask` (the supplementary germline-frequency mask,
  on by default under `tosca_improved`) now auto-fetches its ~7.5GB
  resource via the new `tosca-ref-gnomad-v4-joint` GHCR bundle when it
  isn't already present locally, instead of silently running without this
  validated, zero-recall-cost gain. No local-build fallback (the source
  build is an 8-12h manual step) — a missing/unreachable bundle just
  leaves the mask off, same as before this bundle existed.
- **Fixed**: a stale, independent copy of the gnomAD-v4-mask on/off
  decision in `workflows/tosca.nf` meant `GNOMAD_V4_MASK` could silently
  never run even when the resource above was fetched successfully. See
  [`docs/reference-bundles.md`](docs/reference-bundles.md) for the full
  writeup (also covers a separate, now-fixed bundle-corruption incident
  from building it under heavy concurrent CPU load).
- **Added**: external validation against
  [nf-core/sarek](https://nf-co.re/sarek) (stock tumor-only Mutect2,
  current GATK, same SEQC2 truth set/BED/scoring) — TOSCA beats it on
  both tissues (SNV F1 +0.071 FF / +0.109 FFPE), confirming the validated
  tuning is doing real work, not just matching what a generic modern
  pipeline already gets. See
  [`docs/pipeline-comparison-sarek-2026-10.md`](docs/pipeline-comparison-sarek-2026-10.md).
- **Closed, not promoted**: `-B 3` (BWA mismatch penalty, sarek's own
  tumor-sample flag) looked like a real, small gain in isolation
  (+0.8 F1pt FF) against the pre-1.1.0 baseline, but re-tested on FFPE
  against *this* release's new baseline (FAA off, `TLOD≥7` on) it's net
  negative (F1 0.7299→0.7284) — `TLOD≥7` already removes much of the same
  noise `-B 3` used to help filter. One negative tissue fails this
  project's promotion bar. See
  [`docs/pipeline-comparison-sarek-2026-10.md`](docs/pipeline-comparison-sarek-2026-10.md)
  §6's closing note.

## 1.0.0 — 2026-09-29 (first collaborator-testing release)

Tumor-only GDC/GATK4 Mutect2 somatic pipeline, validated against SEQC2
HCC1395 (FF + FFPE). Full parameter reference and validation numbers:
[`docs/USER_MANUAL.md`](docs/USER_MANUAL.md) (§9 for the two `calling_mode`s,
§16 for current headline scores). GDC-parity boundary and per-lever
rationale: [`docs/gdc-reproducibility.md`](docs/gdc-reproducibility.md).

Current headline (SNV, PASS, `calling_mode=tosca_improved`,
`annotation_mode=gdc`): **F1 0.7873 (FF) / 0.7257 (FFPE)**.

### On by default (`tosca_improved`)

- GDC-parity calling core (BWA-MEM → MarkDuplicates → BQSR → Mutect2 →
  FilterMutectCalls), plus four SEQC2-measured levers: `bwa mem -M`, Alu
  exclusion at calling time, a tuned `FilterMutectCalls` indel prior, and
  Mills added to BQSR known-sites.
- Common-variant mask (`POPAF<6`) — GDC's own `common_in_exac` post-filter.
- gnomAD v4.1 joint-release mask (`--gnomad_v4_mask`) — added 2026-09-21,
  a real precision gain at zero recall cost.
- `FilterAlignmentArtifacts` (experimental) and the read-orientation-model
  filter (FFPE only).
- Custom systematic-noise baseline, `vaf` mode, for FFPE only (off for FF).

### Opt-in (documented, not default)

- `--second_caller lofreq` / `--consensus_filter` — higher precision,
  real recall cost (+0.9 F1pt / −8.6 recall pt).
- `--clinical` (+ `--hotspot_rescue`, `--report_all_tiers`,
  `--f_score_beta`) — recall-priority preset for diagnostic use.
- `--hires_contam` — denser contamination-estimation resource for
  targeted panels; not scoreable on a cell line, correctness lever only.
- `--clinvar_benign_mask` — real but marginal (+0.08 F1pt, costs 1 TP).
- `--snb_filter` / `--apply_custom_snb` — override the FFPE default or
  enable annotation-only tagging on FF.

### Closed, do not re-propose

Each of these was scored on both FF and FFPE (or explicitly could not be,
noted below) against the SEQC2 truth set and found net-negative or
impractical — see the linked doc for the full writeup before retrying:

- Custom SEQC2 panel-of-normals (`--pon_local`) — net worse than the
  default 1000G PoN on both tissues.
- Naive VarDict candidate rescue — 1555:1 FP:TP after filtering.
- Octopus + a *real* matched normal — positive rescue signal (30% of
  Mutect2's never-proposed candidates, good FP:TP) but rejected: needs a
  real normal (TOSCA is tumor-only by design) and took ~9h/sample even on
  28 threads. `docs/next-accuracy-frontiers-2026-09.md`.
- `--gnomad_v4_local` (swap the germline resource itself, rather than an
  additive mask) — worse than the joint mask on both tissues.
- Post-hoc rescue via `GERMQ` (forgive the `POPAF<6` filter) and via
  independent raw-BAM pileup features (PCR-duplicate/homopolymer
  signatures) — both tested systematically, neither beats the current
  filter set. A secondary `TLOD≥8` filter *does* show a real, both-tissue
  validated gain and remains a documented, **not-yet-default** candidate.
  `docs/mutect2-rescue-filter-igv-review-2026-09.md`.

### Known limitation

The dominant remaining recall gap (SEQC2 ceiling ~84% SNV / ~68% indel) is
Mutect2's own candidate-generation step never proposing roughly half of
its missed true positives — not a filtering problem. See
`docs/next-accuracy-frontiers-2026-09.md` §5.
