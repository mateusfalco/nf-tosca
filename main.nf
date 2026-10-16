#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// ========================================================
// 1. IMPORTS
// ========================================================
include { TOSCA }                                                                                              from './workflows/tosca.nf'
include { FETCH_OSF_FILE as FETCH_ALU_BED; FETCH_OSF_FILE as FETCH_WES_SNB; FETCH_OSF_FILE as FETCH_FFPE_SNB } from './modules/local/custom/fetch_osf/main'
include { BUILD_PON_SUBWORKFLOW }                                                                              from './subworkflows/local/build_pon'

// ========================================================
// 2. FUNCTION DECLARATIONS
// ========================================================
def getLogo() {
    return """\
\033[38;5;198m        __             _  ________  _  __  __  __  _____ \033[0m
\033[38;5;163m   ____/ /_      ____ / | / / ____/ | |/ / / / / / / ___/ \033[0m
\033[38;5;135m  / __  / /_____/    /  |/ / __/    |   / / / / /  \\__ \\  \033[0m
\033[38;5;87m / / / / __/___/    / /|  / /___    /   |/ /_/ / ___/ /   \033[0m
\033[38;5;51m/_/ /_/\\__/        /_/ |_/_____/   /_/|_|\\____/ /____/    \033[0m

\033[38;5;51m======================================================================\033[0m
\033[38;5;198m nf-NEXUS-6 / TOSCA:\033[0m GDC/TCGA Tumor-Only Somatic Caller Pipeline
\033[38;5;51m======================================================================\033[0m"""
}

def helpMessage() {
    log.info getLogo()
    log.info """\
    Usage:
    nextflow run main.nf -profile <docker|singularity|conda> [OPTIONS]

    Core Parameters:
      --input            Path to samplesheet.csv (Required)
      --outdir           Directory to save results (Default: ./results)
      --tissue_type      'FFPE' or 'FF' (Default: FFPE)
      --target_bed       BED file for WES capture regions (Optional, highly recommended for exomes)
      --pon_local        Local bgzipped PoN VCF to use for calling instead of the default
                         params.pon_url (e.g. one built with --mode build_pon) (Optional)
      --gnomad_v4_local  Local AF-only gnomAD v4.1 germline-resource (built by
                         scripts/build_gnomad_v4_resource.sh) INSTEAD of the bundled
                         2017/~v2-era default (the internal swap) -- CLOSED NEGATIVE
                         on both releases tried (exomes F1 0.77->0.35, joint F1
                         0.77->0.49), see docs/next-accuracy-frontiers-2026-09.md
                         §2b/§2c (Optional, not recommended)
      --gnomad_v4_mask   Local AF-only gnomAD v4.1 "joint" resource (built with
                         --release joint --filter-mode ac0-exclude) used as a
                         SUPPLEMENTARY external mask after Mutect2's own
                         (2017-resource-based) calling -- unlike --gnomad_v4_local,
                         never touches Mutect2's own POPAF, only adds
                         INFO/GNOMAD4_AF + an extra drop term (--gnomad_v4_mask_af,
                         default 0.01). SEQC2-VALIDATED POSITIVE on both tissues
                         (FF +1.27 F1pt, FFPE +1.35 F1pt, zero TP cost) and now a
                         tosca_improved DEFAULT -- auto-enabled when
                         ref_cache/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz
                         exists locally (never on strict_gdc). Pass an explicit
                         path to override, or --skip_gnomad_v4_mask to disable even
                         when the file is present. See
                         docs/next-accuracy-frontiers-2026-09.md §2c (Optional)
      --skip_gnomad_v4_mask  Disable the tosca_improved gnomAD v4 joint-mask
                         default even when the resource file is present locally
                         (Default: false)

    Calling / annotation mode:
      --calling_mode     'tosca_improved' (default, SEQC2-validated) | 'strict_gdc' (GDC
                         DNA-Seq algorithmic parity -- drops the measured improvements)
      --af_of_alleles_not_in_resource  Mutect2's prior for a candidate allele not already
                         in --germline-resource (Default: unset for both calling_modes --
                         GATK's own auto-compute, ~5e-8/POPAF~7.3. GDC's own documented
                         value, 2.5e-06, was tried as a strict_gdc default and reverted
                         2026-10-16: FilterMutectCalls' own GERMQ collapsed to 1 on every
                         chr21 candidate, for both calling_modes -- not confirmed whether
                         this generalizes past chr21's tiny candidate pool. See
                         docs/gdc-reproducibility.md note 5d before setting this explicitly)
      --annotation_mode  'gdc' (default, Ensembl 104 -- matches the validation) | 'latest'
                         (Ensembl 116, gnomAD v4.1, MANE, richer VEP flags)
      --refs_source      'ghcr' (default, pre-built bundles) | 'url' (upstream downloads)
      --hires_contam     Use a ~7M-site gnomAD-derived common-SNP resource for the
                         contamination estimate instead of small_exac_common_3 (~59k) --
                         for targeted panels; opt-in (Default: false)

    Post-FilterMutectCalls filtering (05b_masked_vcfs/) -- tosca_improved defaults,
    SEQC2-validated 2026-09 (see docs/gdc-reproducibility.md for the full methodology):
      --popaf_threshold  Common-variant mask cutoff, INFO/POPAF < N (Default: 6 for
                         tosca_improved, 2 for strict_gdc / GDC's 'common_in_exac').
                         The single biggest accuracy lever found: SEQC2 FF F1 +6.8pt /
                         FFPE +7.6pt over the old default of 2, at no extra recall cost.
      --skip_common_variant_filter  Disable the common-variant mask entirely
      --filter_alignment_artifacts  GATK FilterAlignmentArtifacts after FilterMutectCalls
                         -- realigns candidates genome-wide, flags mapping artifacts
                         (Default: false for tosca_improved -- marginal SEQC2 gain not
                         worth it once stacked with snb_filter=vaf; true for strict_gdc
                         -- GDC's own pipeline always runs this step. GATK marks the
                         tool EXPERIMENTAL). Pass 'true'/'false' to override either
                         mode's default. Needs a BWA-mem index image -- pulled as the
                         opt-in `bwa-img` GHCR bundle
                         (--refs_source ghcr, only fetched when this is on) or built
                         locally in ~90-150min (--refs_source url); --bwa_img overrides
                         either with your own.
      --apply_custom_snb Soft-tag calls matching the Illumina DRAGEN systematic-noise
                         baseline (SNB* INFO cols -> MAF); annotation only (Default: false)
      --snb_filter       'vaf' (drop SNB matches with tumor AF <= SNB_MAX; SEQC2 F1
                         +0.3-0.4 pt on top of the two levers above) | 'all' (drop every
                         SNB match; F1 -1.8 pt, not recommended). Implies the SNB tag --
                         no need to also pass --apply_custom_snb. Default: 'vaf' under
                         tosca_improved (--skip_snb_filter to opt out), null/off under
                         strict_gdc.
      --assay_condition  'wes' | 'ffpe' -- which noise baseline to pull. Default:
                         follows --tissue_type (FF->'wes', FFPE->'ffpe')
      --second_caller    'lofreq' -- run LoFreq on the post-BQSR CRAM, tag INFO/CONFIRMED
      --consensus_filter Also drop unconfirmed SNV PASS calls (Mutect2 n LoFreq consensus;
                         high-precision, -8.6 recall pt -- requires --second_caller)

    Copy number (opt-in, tosca_improved only):
      --call_cnv         Tumor-only copy-number calling via CNVkit (flat reference, no
                         panel of normals needed), independent of SNV/indel calling --
                         output in 09_cnv/, never touches the MAF. Works with any capture
                         kit (auto-adapts to on-target-only vs. on+off-target/CNV-backbone
                         probes); without backbone probes, resolution is gene/arm-level
                         only. Not offered under --calling_mode strict_gdc (Optional)

    Clinical / recall-priority (diagnostic use):
      --clinical         Preset: --hotspot_rescue + --report_all_tiers + --f_score_beta 1.5
      --hotspot_rescue   Force-keep + INFO/HOTSPOT any candidate at a curated pathogenic/
                         oncogenic position (default source: ClinVar P/LP + Oncogenic)
      --hotspot_vcf      Override the hotspot source with your own GRCh38 VCF
      --report_all_tiers Emit every Mutect2 candidate to the MAF with INFO/TOSCA_TIER
                         (hotspot|pass|review|masked|rejected); nothing dropped
      --f_score_beta     FilterMutectCalls --f-score-beta (recall vs precision; Default: 1.0)
      --clinvar_benign_mask  Drop PASS calls at a curated ClinVar Benign/Likely_benign
                         position (curation-based, not frequency-based -- catches a
                         variant ClinVar flags benign even if rare/private in gnomAD).
                         Idea from Del Corvo et al. 2022. SEQC2-validated on both tissues:
                         real but marginal (+0.08 F1pt each, costs 1 TP per tissue) --
                         opt-in only, see docs/next-accuracy-frontiers-2026-09.md §3b (Optional)

    OPT-IN: Panel-of-Normals builder (never runs unless requested):
      --mode build_pon        Build a custom PoN instead of the default calling run
      --normals_samplesheet   Path to a normals samplesheet (same 5-column format as --input)
      --pon_outdir            Where to write the resulting pon.vcf.gz (Default: ./pon_output)
    See validation/docs/METHODOLOGY.md's "Panel of Normals" section for the full design.
    ======================================================================
"""
}

// ========================================================
// 2b. SAMPLESHEET PARSING (shared by the calling + build_pon paths)
// ========================================================
// Columns: patient,sample,lane,fastq_1,fastq_2
//   - `sample`  : required. The output identity; rows sharing it are the
//                 SAME sample (multiple lanes) and are merged after
//                 alignment (BWA per-lane -> samtools merge -> MarkDuplicates
//                 on the union, the GDC order).
//   - `lane`    : optional. A per-row read-group discriminator. If blank,
//                 synthesised as L001, L002, ... in row order.
//   - `fastq_1` : required. A .fastq.gz OR an unaligned .bam (routed through
//                 BIOBAMBAM2_BAMTOFASTQ). `fastq_2` is required for FASTQ,
//                 ignored for BAM.
// Emits: tuple( meta = [id, tissue, lane, n_lane, is_bam], reads )
//        reads = [R1, R2] for FASTQ, [BAM] for BAM input.
def parseSamplesheet(sheet) {
    if( !sheet )
        error "No samplesheet given. Pass --input <samplesheet.csv> (or --normals_samplesheet for --mode build_pon). " +
              "If you copy-pasted a multi-line `nextflow run` command, a stray space after a trailing '\\' breaks it -- " +
              "put the command on one line or run it from a script."
    Channel.fromPath(sheet, checkIfExists: true)
        .splitCsv(header: true, sep: ',')
        .map { row ->
            def s    = row.sample?.toString()?.trim()
            def lane = row.lane?.toString()?.trim()
            def f1   = row.fastq_1?.toString()?.trim()
            // header is parsed by name; if a row has fewer values than the
            // header has columns, splitCsv shifts everything left -> `lane`
            // ends up holding a file path. Catch that with a clear message.
            if( lane && (lane.contains('/') || lane ==~ /(?i).*\.(fastq|fq|bam)(\.gz)?$/) )
                error "samplesheet: the 'lane' column looks like a file path ('${lane}'). " +
                      "Every row needs 5 comma-separated fields: patient,sample,lane,fastq_1,fastq_2 " +
                      "(leave a field empty rather than dropping it). Offending row: ${row}"
            if( !s )
                error "samplesheet: a row has no 'sample' value. Header must include a 'sample' column and every row a value for it. Row: ${row}"
            if( !f1 )
                error "samplesheet: sample '${s}' has no 'fastq_1'. Row: ${row}"
            tuple(s, row)
        }
        .groupTuple()
        .flatMap { s, rows ->
            rows.withIndex().collect { row, i ->
                def lane   = (row.lane?.toString()?.trim()) ?: ('L' + String.format('%03d', (i as int) + 1))
                def r1     = file(row.fastq_1.toString().trim(), checkIfExists: true)
                def is_bam = r1.name.toLowerCase().endsWith('.bam')
                def reads
                if( is_bam ) {
                    reads = [ r1 ]
                } else {
                    def f2 = row.fastq_2?.toString()?.trim()
                    if( !f2 ) error "samplesheet: sample '${s}' lane '${lane}' is FASTQ but has no 'fastq_2'"
                    reads = [ r1, file(f2, checkIfExists: true) ]
                }
                def meta = [ id: s, tissue: params.tissue_type, lane: lane, n_lane: rows.size(), is_bam: is_bam ]
                tuple(meta, reads)
            }
        }
}

// ========================================================
// 2B. calling_mode-RESOLVED DEFAULTS (2026-09 accuracy pass; see
//     docs/gdc-reproducibility.md) -- each still explicitly overridable via
//     its own --param. NOTE: `params.x = value` reassignment does NOT work
//     here -- inside DSL2's `workflow { }` block it silently no-ops (doesn't
//     even propagate to later lines in the same block), and bare top-level
//     statements outside a process/workflow/function are a compile error.
//     So these are read-only resolver functions, called wherever the
//     effective value is needed -- and the SAME ternary is duplicated
//     inline (kept in sync -- see comments) in workflows/tosca.nf,
//     subworkflows/local/prepare_references.nf, and
//     modules/local/bcftools/postfilter/main.nf, which are separate
//     compilation units with no access to functions defined here.
// ========================================================
def effectivePopafThreshold() {
    return params.popaf_threshold != null ? params.popaf_threshold : (params.calling_mode == 'strict_gdc' ? 2 : 6)
}
def effectiveFilterAlignmentArtifacts() {
    // Nextflow's CLI parser hands a bare `--filter_alignment_artifacts false`
    // to a null-defaulted param as the STRING "false", not a Boolean -- and
    // a non-empty String is truthy in Groovy, so `params.x != null ?
    // params.x : ...` alone silently keeps FAA ON even when a user
    // explicitly tried to turn it off (found 2026-10-03 while trying to do
    // exactly that for an ablation test -- see
    // docs/next-accuracy-frontiers-2026-09.md Sec 6 item 3). Comparing via
    // .toString() handles a real Boolean, a CLI string, or a params-file
    // YAML boolean identically.
    // tosca_improved: default OFF since 2026-10-04 (was ON) -- SEQC2-
    // validated on both tissues: with snb_filter=vaf already covering most
    // of the same ground, FAA's own marginal contribution is a real but
    // small net gain (~3-4 TP cost for ~9-10 FP removed, +0.09 F1pt both FF
    // and FFPE -- see docs/next-accuracy-frontiers-2026-09.md Sec 6 item 3),
    // not worth the extra EXPERIMENTAL-labeled GATK dependency by itself.
    // strict_gdc: default ON (added 2026-10-16) -- GDC's own CWL
    // (gatk4.2.4.1_mutect2_workflow.cwl) chains filter_alignment_artifacts
    // unconditionally after FilterMutectCalls, with no `when` gate, for
    // every run, tumor-only included. strict_gdc exists for algorithmic
    // parity, so it must run this step regardless of whether it happens to
    // help SEQC2 F1. --filter_alignment_artifacts explicitly true/false
    // overrides either calling_mode's default.
    def v = params.filter_alignment_artifacts
    if (v != null) return !(v.toString() == 'false')
    return params.calling_mode == 'strict_gdc'
}
def effectiveAfOfAllelesNotInResource() {
    // null for BOTH calling_modes -- "don't pass the flag" (GATK's own
    // auto-compute, sentinel -1.0, which resolves empirically to
    // POPAF~7.3, i.e. ~5e-8 -- confirmed 2026-10-16 by running Mutect2
    // directly with and without the flag on the same chr21 BAM/intervals).
    //
    // GDC's own documented pipeline sets --af-of-alleles-not-in-resource
    // 2.5e-06 (POPAF~5.6). Tried as the strict_gdc default 2026-10-16,
    // REVERTED THE SAME DAY: on the chr21 smoke test, FilterMutectCalls'
    // own INFO/GERMQ collapsed to 1 on literally every candidate (560/560)
    // -- not a downstream masking artifact (strict_gdc's popaf_threshold=2
    // is nowhere near the new sentinel, ruling out the
    // BCFTOOLS_POSTFILTER-mask-collision theory that *does* explain the
    // separate, also-reverted tosca_improved regression, see
    // docs/gdc-reproducibility.md note 5d for that one) -- the collapse
    // happens directly inside FilterMutectCalls' own germline-probability
    // model, before any TOSCA-specific filtering runs. Most likely a
    // small-sample artifact of GATK's internal EM-style prior fitting on
    // chr21's tiny candidate pool (484-560 sites) rather than something
    // that would recur at real full-exome scale (GDC's own production
    // pipeline evidently doesn't hit this), but that is UNCONFIRMED -- not
    // tested at full scale. Until it is, this flag defaults to null for
    // both calling_modes; still available as an explicit, user-set
    // override for anyone who wants to test it on real data.
    return params.af_of_alleles_not_in_resource
}
def effectiveTlodMin() {
    return params.tlod_min != null ? params.tlod_min : ((params.calling_mode != 'strict_gdc' && !params.skip_tlod_filter) ? 7 : null)
}
def effectiveSnbFilter() {
    return params.snb_filter ?: ((params.calling_mode != 'strict_gdc' && !params.skip_snb_filter) ? 'vaf' : null)
}
def effectiveAssayCondition() {
    // null (default) -> follow --tissue_type: FF gets the WES noise
    // baseline, FFPE gets the FFPE one -- these are the baselines the
    // SEQC2 validation actually scored against for each tissue (see
    // docs/systematic-noise-baseline.md). Before 2026-10-16 this param
    // defaulted to the literal string 'ffpe' regardless of --tissue_type,
    // so a plain `--tissue_type FF` run silently applied the FFPE-specific
    // artifact baseline to fresh-frozen data -- found answering a user
    // question about the README's own FF example command, which hit
    // exactly this. An explicit --assay_condition still overrides either
    // way (e.g. an FFPE sample on a non-exome/WGS-ish prep that wants the
    // WES baseline anyway, or vice versa).
    return params.assay_condition ?: (params.tissue_type == 'FF' ? 'wes' : 'ffpe')
}
def effectiveGnomadV4Mask() {
    if (params.gnomad_v4_mask != null) return params.gnomad_v4_mask
    if (params.calling_mode == 'strict_gdc' || params.skip_gnomad_v4_mask) return null
    def default_path = "${params.ref_cache_dir}/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz"
    return file(default_path).exists() ? default_path : null
}
// Display-only: true when the joint-resource file isn't local yet but
// prepare_references.nf is about to attempt a GHCR fetch for it (mirrors
// that subworkflow's want_gnomad_v4_mask_fetch condition -- separate
// compilation unit, can't share the boolean directly).
def willFetchGnomadV4Mask() {
    return params.gnomad_v4_mask == null && params.calling_mode != 'strict_gdc' &&
        !params.skip_gnomad_v4_mask && params.refs_source == 'ghcr' &&
        !file("${params.ref_cache_dir}/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz").exists()
}

// ========================================================
// 3. MAIN WORKFLOW
// ========================================================
workflow {
    // --- HELP VALIDATION ---
    if (params.help) {
        helpMessage()
        exit 0
    }

    // --- EARLY GUARD: --gnomad_v4_mask only takes null (auto) or a file
    //     path, never true/false (use --skip_gnomad_v4_mask for that).
    //     Passing --gnomad_v4_mask false/true on the CLI arrives as the
    //     Groovy-truthy String "false"/"true", not a Boolean -- without this
    //     guard that silently resolves to "use a file literally named
    //     'false'/'true'", which only surfaces later as a confusing
    //     checkIfExists failure deep in reference preparation. Fail fast
    //     here instead, found 2026-10-06 auditing the same CLI-string class
    //     of bug already fixed for --filter_alignment_artifacts.
    if (params.gnomad_v4_mask != null && params.gnomad_v4_mask.toString() in ['true', 'false']) {
        error "--gnomad_v4_mask takes a file path, not true/false. " +
              "To turn the mask off, use --skip_gnomad_v4_mask (true/false both work there). " +
              "To use the auto-resolved default, omit --gnomad_v4_mask entirely."
    }

    if (params.mode == 'build_pon') {
        // ====================================================================
        // OPT-IN: build a custom Panel of Normals from a user-supplied set of
        // normal-sample FASTQs (GATK's own PoN recipe: per-sample Mutect2 in
        // PoN-training mode -> GenomicsDBImport -> CreateSomaticPanelOfNormals).
        // Only runs when explicitly requested via `--mode build_pon`; the
        // default `params.mode` ('somatic_calling', see nextflow.config)
        // always takes the branch below instead, unchanged. Design rationale
        // in validation/docs/METHODOLOGY.md's "Panel of Normals" section.
        //
        // Usage:
        //   nextflow run main.nf --mode build_pon --target_bed <bed> \
        //     --normals_samplesheet <csv> --pon_outdir <dir>
        //
        // --normals_samplesheet uses the same 5-column format as the default
        // --input samplesheet (patient,sample,lane,fastq_1,fastq_2), one row
        // per normal sample. The resulting PoN VCF is written under
        // --pon_outdir; point a normal (--mode somatic_calling) TOSCA run's
        // --pon_local at it to use it for calling (SANITIZE_LOCAL_PON caches
        // it separately, so the default PoN's storeDir copy is never
        // clobbered) -- see METHODOLOGY.md's "Panel of Normals" section.
        // ====================================================================
        if (!params.normals_samplesheet) {
            error "BUILD_PON requires --normals_samplesheet <csv> (same 5-column format as the default --input samplesheet, one row per normal sample)."
        }

        log.info getLogo()
        log.info """\
 Mode             : build_pon (opt-in Panel-of-Normals builder)
 Normals sheet    : ${params.normals_samplesheet}
 PoN output dir   : ${params.pon_outdir}
 Target BED       : ${params.target_bed ? params.target_bed : 'Not Provided'}
======================================================================
"""

        ch_normals_input = parseSamplesheet(params.normals_samplesheet)

        ch_fasta_url = Channel.value(params.fasta_url)

        ch_dbsnp_url      = Channel.value(params.dbsnp_url)
        ch_pon_url        = Channel.value(params.pon_url)
        ch_pon_tbi_url    = Channel.value("${params.pon_url}.tbi")
        ch_gnomad_url     = Channel.value(params.gnomad_url)
        ch_gnomad_tbi_url = Channel.value("${params.gnomad_url}.tbi")
        ch_contam_url     = Channel.value(params.contam_url)
        ch_contam_tbi_url = Channel.value("${params.contam_url}.tbi")
        ch_mills_url      = Channel.value(params.mills_url)
        ch_mills_tbi_url  = Channel.value("${params.mills_url}.tbi")

        BUILD_PON_SUBWORKFLOW(
            ch_normals_input,
            ch_fasta_url,
            ch_dbsnp_url,
            ch_pon_url,
            ch_pon_tbi_url,
            ch_gnomad_url,
            ch_gnomad_tbi_url,
            ch_contam_url,
            ch_contam_tbi_url,
            ch_mills_url,
            ch_mills_tbi_url
        )

        BUILD_PON_SUBWORKFLOW.out.pon_vcf
            .combine(BUILD_PON_SUBWORKFLOW.out.pon_tbi)
            .subscribe { vcf, tbi ->
                log.info "BUILD_PON complete: ${vcf}\n  (also published under ${params.pon_outdir}/ -- see conf/modules.config's GATK_CREATESOMATICPANELOFNORMALS publishDir)\n  Point a normal TOSCA run's --pon_local at this file to use it for calling -- see validation/docs/METHODOLOGY.md's \"Panel of Normals\" section."
            }
        return
    }

    // --- REPRODUCIBILITY LOG ---
    assert params.calling_mode in ['tosca_improved', 'strict_gdc'] : "calling_mode must be 'tosca_improved' or 'strict_gdc' (got '${params.calling_mode}')"
    assert params.tissue_type in ['FF', 'FFPE'] : "tissue_type must be 'FF' or 'FFPE' (got '${params.tissue_type}')"
    assert params.annotation_mode in ['gdc', 'latest'] : "annotation_mode must be 'gdc' or 'latest' (got '${params.annotation_mode}')"
    assert params.refs_source in ['ghcr', 'url'] : "refs_source must be 'ghcr' or 'url' (got '${params.refs_source}')"
    if (params.assay_condition) {
        assert params.assay_condition in ['wes', 'ffpe'] : "assay_condition must be 'wes' or 'ffpe' (got '${params.assay_condition}')"
    }
    if (params.snb_filter) {
        assert params.snb_filter in ['vaf', 'all'] : "snb_filter must be 'vaf' or 'all' (got '${params.snb_filter}')"
        // --snb_filter implies the SNB soft-tag (BCFTOOLS_ANNOTATE) -- one flag
        // is enough; the fetch/annotate blocks below also gate on snb_filter.
    }
    if (params.second_caller) {
        assert params.second_caller in ['lofreq'] : "second_caller must be 'lofreq' (got '${params.second_caller}')"
    }
    if (params.consensus_filter) {
        assert params.second_caller : "consensus_filter requires --second_caller"
    }

    log.info getLogo()
    log.info """\
 Profile          : ${workflow.profile}
 Samplesheet      : ${params.input}
 Output Dir       : ${params.outdir}
 Resource ceiling : ${ (params.max_cpus ? Math.min(params.max_cpus as int, nextflow.util.SysHelper.getAvailCpus()) : nextflow.util.SysHelper.getAvailCpus()) } CPUs / ${ params.max_memory ? ([ (params.max_memory as nextflow.util.MemoryUnit), nextflow.util.SysHelper.getAvailMemory() ].min()) : nextflow.util.SysHelper.getAvailMemory() } per task${ (params.max_cpus || params.max_memory) ? '  (capped by --max_cpus/--max_memory)' : '  (auto-detected)' }
 Tissue Type      : ${params.tissue_type}
 Target BED       : ${params.target_bed ? params.target_bed : 'Not Provided'}
 Calling mode     : ${params.calling_mode}${params.calling_mode == 'strict_gdc' ? '  (GDC-parity: -T 0 / no Alu -XL / default indel prior / orientation model always / FAA always)' : '  (SEQC2-validated: -M / Alu -XL / raised indel prior / orientation model on FFPE)'}
 AF not-in-resource: ${effectiveAfOfAllelesNotInResource() != null ? effectiveAfOfAllelesNotInResource() + '  (explicit override)' : "GATK auto (~5e-8, POPAF~7.3)"}
 Contamination    : ${params.hires_contam ? 'hi-res gnomAD common SNPs (AF ' + params.hires_contam_af_min + '-' + params.hires_contam_af_max + ')' : 'small_exac_common_3 (default)'}${params.target_bed && params.calling_mode != 'strict_gdc' ? ' + BED intersection' : ''}
 Second caller    : ${params.second_caller ? params.second_caller + (params.consensus_filter ? '  (consensus filter: keep only confirmed PASS)' : '  (tag only -- INFO/CONFIRMED)') : 'none'}
 Post-filter      : ${!params.skip_common_variant_filter ? 'common variants (POPAF<' + effectivePopafThreshold() + ')' : 'none'}${effectiveSnbFilter() ? ' + SNB drop (' + effectiveSnbFilter() + ')' : ''}${effectiveTlodMin() != null ? ' + TLOD<' + effectiveTlodMin() + ' drop' : ''}${params.consensus_filter ? ' + drop unconfirmed' : ''}
 Alignment filter : ${effectiveFilterAlignmentArtifacts() ? 'GATK FilterAlignmentArtifacts (EXPERIMENTAL)' : 'off'}
 gnomAD v4 mask   : ${effectiveGnomadV4Mask() ? effectiveGnomadV4Mask() + '  (drop PASS calls with GNOMAD4_AF > ' + params.gnomad_v4_mask_af + ')' : (willFetchGnomadV4Mask() ? 'pending -- will attempt GHCR fetch (tosca-ref-gnomad-v4-joint)' : 'off' + (params.calling_mode == 'strict_gdc' ? ' (strict_gdc)' : (params.skip_gnomad_v4_mask ? ' (--skip_gnomad_v4_mask)' : ' (joint resource not found locally, refs_source=url)')))}
 Custom SNB       : ${(params.apply_custom_snb || effectiveSnbFilter()) ? 'Enabled (' + effectiveAssayCondition() + ')' + (effectiveSnbFilter() ? ' -- drop ' + effectiveSnbFilter() : ' -- annotation only') : 'Disabled'}
 Clinical/recall  : ${ (params.clinical || params.hotspot_rescue || params.report_all_tiers || (params.f_score_beta as BigDecimal) != 1.0) ? ((params.clinical ? 'clinical preset -- ' : '') + 'hotspot rescue=' + (params.clinical || params.hotspot_rescue) + ', tiered MAF=' + (params.clinical || params.report_all_tiers) + ', f-score-beta=' + ((params.clinical && (params.f_score_beta as BigDecimal) == 1.0) ? '1.5' : params.f_score_beta)) : 'off' }

 [References]
 Source           : ${params.refs_source == 'ghcr' ? 'GHCR bundles (' + params.refs_registry + ')' : 'upstream URLs (--refs_source url)'}
 FASTA            : ${params.refs_source == 'ghcr' ? params.refs_genome_tag : params.fasta_url}
 GATK VCFs        : ${params.refs_source == 'ghcr' ? params.refs_vcfs_tag : 'dbSNP/gnomAD/Mills/contam from cloud URLs'}
 PoN              : ${params.pon_local ? params.pon_local + '  (local, --pon_local)' : (params.refs_source == 'ghcr' ? params.refs_vcfs_tag : params.pon_url)}
 Annotation mode  : ${params.annotation_mode}  (VEP 116.2 binary, cache ${params.annotation_mode == 'latest' ? params.vep_latest_cache_version : params.vep_gdc_cache_version})
 VEP Cache        : ${params.refs_source == 'ghcr' ? (params.annotation_mode == 'latest' ? params.refs_vep_latest_tag : params.refs_vep_gdc_tag) : (params.annotation_mode == 'latest' ? params.vep_latest_url : params.vep_gdc_url)}
======================================================================
"""

    // --- INPUT PROCESSING (SAMPLESHEET) ---
    ch_input = parseSamplesheet(params.input)

    // ========================================================
    // --- PARALLEL MODULE STAGING (SaaS Architecture) ---
    // ========================================================

    // 1. FASTA acquisition is delegated to PREPARE_REFERENCES (GHCR genome
    //    bundle, or PREPARE_GDC_FASTA on --refs_source url) -- just pass the URL.
    ch_fasta_url = Channel.value(params.fasta_url)

    // 2. Passing VCF URLs as Values
    ch_dbsnp_url      = Channel.value(params.dbsnp_url)
    ch_pon_url        = Channel.value(params.pon_url)
    ch_pon_tbi_url    = Channel.value("${params.pon_url}.tbi")
    ch_gnomad_url     = Channel.value(params.gnomad_url)
    ch_gnomad_tbi_url = Channel.value("${params.gnomad_url}.tbi")
    ch_contam_url     = Channel.value(params.contam_url)
    ch_contam_tbi_url = Channel.value("${params.contam_url}.tbi")
    ch_mills_url      = Channel.value(params.mills_url)
    ch_mills_tbi_url  = Channel.value("${params.mills_url}.tbi")

    // ========================================================
    // --- TOSCA FILTERS STAGING (OSF LAZY LOADING) ---
    // ========================================================

    // 1. Fetch Alu BED for calling-time hard masking (Mutect2 -XL).
    //    calling_mode == 'strict_gdc' skips it: GDC does not exclude Alu
    //    regions at calling time (it masks NonExonic at MAF time instead) --
    //    see docs/gdc-reproducibility.md 5b.
    if (params.calling_mode == 'strict_gdc') {
        ch_alu_bed = Channel.value([])
    } else {
        ch_alu_url = Channel.value(params.alu_bed_url)
        // O módulo recebe: [ URL_Arquivo1, URL_Arquivo2, Nome_Saida1, Nome_Saida2 ]
        FETCH_ALU_BED(ch_alu_url, Channel.value("null"), "Alu_regions_hg38_clean.bed", "null")
        ch_alu_bed = FETCH_ALU_BED.out.file1
    }

    // 2. Fetch Systematic Noise Baseline (SNB) based on assay condition.
    //    Gate MUST match workflows/tosca.nf's BCFTOOLS_ANNOTATE gate exactly
    //    (effectiveSnbFilter() duplicated there -- see that file) or the
    //    fetched ch_snb_vcf and the annotate step's expectation diverge.
    ch_snb_vcf = Channel.empty()
    if (params.apply_custom_snb || effectiveSnbFilter()) {
        if (effectiveAssayCondition() == 'wes') {
            ch_wes_url = Channel.value(params.wes_snb_url)
            ch_wes_tbi = Channel.value(params.wes_snb_tbi)

            FETCH_WES_SNB(ch_wes_url, ch_wes_tbi, "WES_Systematic_Noise_hg38.vcf.gz", "WES_Systematic_Noise_hg38.vcf.gz.tbi")
            ch_snb_vcf = FETCH_WES_SNB.out.vcf_tbi

        } else if (effectiveAssayCondition() == 'ffpe') {
            ch_ffpe_url = Channel.value(params.ffpe_wgs_snb_url)
            ch_ffpe_tbi = Channel.value(params.ffpe_wgs_snb_tbi)

            FETCH_FFPE_SNB(ch_ffpe_url, ch_ffpe_tbi, "FFPE_Systematic_Noise_hg38.vcf.gz", "FFPE_Systematic_Noise_hg38.vcf.gz.tbi")
            ch_snb_vcf = FETCH_FFPE_SNB.out.vcf_tbi
        } else {
            error "Invalid --assay_condition parameter. Use 'ffpe' or 'wes'."
        }
    }

    // --- MAIN WORKFLOW INVOCATION ---
    TOSCA(
        ch_input,
        ch_alu_bed,
        ch_snb_vcf,
        ch_fasta_url,
        ch_dbsnp_url,
        ch_pon_url,
        ch_pon_tbi_url,
        ch_gnomad_url,
        ch_gnomad_tbi_url,
        ch_contam_url,
        ch_contam_tbi_url,
        ch_mills_url,
        ch_mills_tbi_url
    )
}
