/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT SUBWORKFLOWS AND MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPARE_REFERENCES } from '../subworkflows/local/prepare_references'
include { PREPARE_INTERVALS  } from '../subworkflows/local/prepare_intervals'
include { PREPARE_VEP_CACHE  } from '../modules/local/custom/prepare_vep_cache/main'
include { FETCH_REF_BUNDLE as FETCH_VEP_BUNDLE } from '../modules/local/custom/fetch_ref_bundle/main'
include { PREPROCESSING      } from '../subworkflows/local/preprocessing'
include { SOMATIC_CALLING    } from '../subworkflows/local/somatic_calling'
include { MULTIQC            } from '../modules/local/multiqc/main'
include { VCF2MAF            } from '../modules/local/vcf2maf/main'
include { BCFTOOLS_ANNOTATE  } from '../modules/local/bcftools/annotate/main'
include { GNOMAD_V4_MASK     } from '../modules/local/custom/gnomad_v4_mask/main'
include { PREPARE_CLINVAR_BENIGN } from '../modules/local/custom/prepare_clinvar_benign/main'
include { CLINVAR_BENIGN_MASK    } from '../modules/local/clinvar_benign_mask/main'
include { CNVKIT_CALL            } from '../modules/local/cnvkit/call/main'
include { BCFTOOLS_POSTFILTER } from '../modules/local/bcftools/postfilter/main'
include { GATK_FILTERALIGNMENTARTIFACTS } from '../modules/local/gatk4/filteralignmentartifacts/main'
include { LOFREQ_CALL        } from '../modules/local/lofreq/call/main'
include { CONSENSUS_TAG      } from '../modules/local/consensus/main'
include { PREPARE_HOTSPOTS   } from '../modules/local/custom/prepare_hotspots/main'
include { HOTSPOT_RESCUE     } from '../modules/local/hotspot_rescue/main'
include { PREPARE_CONTAM_RESOURCE } from '../modules/local/custom/prepare_contam_resource/main'
include { ENSEMBL_VEP        } from '../modules/local/ensemblvep/vep/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TOSCA {
    take:
    ch_input          // channel: tuple val(meta), path(reads)
    ch_alu_bed        // channel: path(alu_bed)
    ch_snb_vcf        // channel: path(snb_vcf)
    ch_fasta_url      // channel: val  (params.fasta_url; PREPARE_REFERENCES resolves the FASTA)
    ch_dbsnp_url      // channel: val
    ch_pon_url        // channel: val
    ch_pon_tbi_url    // channel: val
    ch_gnomad_url     // channel: val
    ch_gnomad_tbi_url // channel: val
    ch_contam_url     // channel: val
    ch_contam_tbi_url // channel: val
    ch_mills_url      // channel: val
    ch_mills_tbi_url  // channel: val

    main:
    ch_versions = Channel.empty()

    // calling_mode-resolved defaults (kept in sync with main.nf's
    // effectiveFilterAlignmentArtifacts()/effectiveSnbFilter() and
    // subworkflows/local/prepare_references.nf's identical FAA ternary --
    // separate compilation units, can't share a function). null override ->
    // calling_mode decides. See docs/gdc-reproducibility.md.
    // .toString() comparison, not a bare truthiness/null check -- a CLI
    // `--filter_alignment_artifacts false` arrives as the STRING "false",
    // which is truthy in Groovy; see main.nf's effectiveFilterAlignmentArtifacts()
    // for the full explanation (found 2026-10-03). tosca_improved default
    // OFF since 2026-10-04; strict_gdc default ON since 2026-10-16 (GDC's
    // own CWL runs this step unconditionally) -- see that function's comment.
    def faa_param = params.filter_alignment_artifacts
    def run_faa = (faa_param != null) ? !(faa_param.toString() == 'false') : (params.calling_mode == 'strict_gdc')
    def snb_mode = params.snb_filter ?: ((params.calling_mode != 'strict_gdc' && !params.skip_snb_filter) ? 'vaf' : null)
    // First-order "could the mask conceivably be on" decision -- NOT
    // file-presence-dependent (unlike the pre-2026-10-01 version of this
    // ternary). Since refs_source=ghcr means PREPARE_REFERENCES may still
    // land a real file via a live GHCR fetch even when nothing exists
    // locally yet (see prepare_references.nf's want_gnomad_v4_mask_fetch),
    // a synchronous file.exists() check here can no longer answer "will
    // GNOMAD_V4_MASK have real input" -- only "is a real file sitting on
    // disk right now". Whether to actually INVOKE GNOMAD_V4_MASK is gated
    // below on PREPARE_REFERENCES.out.gnomad_v4_mask's actual runtime
    // content (ch_gnomad_v4_mask_real), not on this boolean alone. This
    // bug (mask silently never running under a GHCR fetch, despite a
    // correctly-fetched-and-sanitized resource) was caught 2026-10-01 by
    // an end-to-end chr21 test: the resource was fetched and sanitized
    // (confirmed on disk, ~8.4GB), but GNOMAD_V4_MASK never executed
    // because this ternary's file.exists() check -- evaluated against the
    // hidden-for-testing local path -- returned false and short-circuited
    // the (then-static) gate below.
    def gnomad_v4_mask_on = params.gnomad_v4_mask != null
        ? true
        : (params.calling_mode != 'strict_gdc' && !params.skip_gnomad_v4_mask)

    // Strict BED initialization for dynamic cache invalidation
    ch_target_bed = params.target_bed ? Channel.fromPath(params.target_bed, checkIfExists: true).first() : Channel.value([])

    // ========================================================================
    // PHASE 0: PREPARE AND SANITIZE REFERENCES
    // ========================================================================
    PREPARE_REFERENCES(
        ch_target_bed,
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
    ch_versions = ch_versions.mix(PREPARE_REFERENCES.out.versions)

    ch_fasta     = PREPARE_REFERENCES.out.fasta
    ch_clean_bed = PREPARE_REFERENCES.out.target_bed
    ch_fai       = PREPARE_REFERENCES.out.fai
    ch_dict      = PREPARE_REFERENCES.out.dict
    ch_bwa_index = PREPARE_REFERENCES.out.bwa_index
    
    // Unpack sanitized tuples
    ch_known_sites     = PREPARE_REFERENCES.out.dbsnp.map { it[0] }
    ch_known_sites_tbi = PREPARE_REFERENCES.out.dbsnp.map { it[1] }
    
    ch_pon_clean       = PREPARE_REFERENCES.out.pon.map { it[0] }
    ch_pon_clean_tbi   = PREPARE_REFERENCES.out.pon.map { it[1] }
    
    ch_gnomad_clean     = PREPARE_REFERENCES.out.gnomad.map { it[0] }
    ch_gnomad_clean_tbi = PREPARE_REFERENCES.out.gnomad.map { it[1] }
    
    ch_contam_clean     = PREPARE_REFERENCES.out.contam.map { it[0] }
    ch_contam_clean_tbi = PREPARE_REFERENCES.out.contam.map { it[1] }

    // --hires_contam: swap small_exac_common_3 (~59k sites) for a ~7M-site
    // common-biallelic-SNP resource derived from the gnomAD germline VCF, so
    // the tumor-only contamination estimate has enough hom-alt sites on a
    // targeted panel. GetPileupSummaries still only walks the capture-BED
    // intersection. See modules/local/custom/prepare_contam_resource/.
    if (params.hires_contam) {
        PREPARE_CONTAM_RESOURCE(
            PREPARE_REFERENCES.out.gnomad.map { vcf, tbi -> tuple(vcf, tbi) }
        )
        ch_versions = ch_versions.mix(PREPARE_CONTAM_RESOURCE.out.versions)
        ch_contam_clean     = PREPARE_CONTAM_RESOURCE.out.vcf_tbi.map { it[0] }
        ch_contam_clean_tbi = PREPARE_CONTAM_RESOURCE.out.vcf_tbi.map { it[1] }
    }

    ch_mills_clean     = PREPARE_REFERENCES.out.mills.map { it[0] }
    ch_mills_clean_tbi = PREPARE_REFERENCES.out.mills.map { it[1] }

    // ========================================================================
    // PHASE 0B: SCATTER/GATHER INTERVALS (Mutect2 + BQSR parallelization)
    // ========================================================================
    // Auto-tune shard count (unless --scatter_count is set explicitly) by
    // BOTH bounds:
    //  - real concurrency: each shard needs 2 cpus, so max_cpus/2 can run
    //    at once; more just queues, paying GATK/JVM startup for nothing.
    //  - region size: the calling region (WES capture BED, or the chr21
    //    smoke test, or WGS) divided by scatter_min_shard_mb -- so a
    //    ~100 Mb exome isn't split into 20 shards each doing seconds of
    //    real work. bqsr_intervals is always whole-genome, but it's cheap
    //    per shard and gathered anyway, so the same count is fine.
    // Upper bound: real concurrency (each shard needs 2 cpus). GATK_SPLITINTERVALS
    // then trims this further to the calling region's actual size (BED span /
    // scatter_min_shard_mb) so a small capture kit isn't over-sharded --
    // that clamp lives in the module (bash) to keep the Nextflow DSL simple.
    def _avail_cpus = (params.max_cpus ?: nextflow.util.SysHelper.getAvailCpus()) as int
    def effective_scatter_count = params.scatter_count ? (params.scatter_count as int)
                                                       : Math.max(1, _avail_cpus.intdiv(2))

    PREPARE_INTERVALS(
        ch_fasta,
        ch_fai,
        ch_dict,
        ch_clean_bed,
        effective_scatter_count
    )
    ch_versions = ch_versions.mix(PREPARE_INTERVALS.out.versions)

    // ========================================================================
    // PHASE 1: PREPROCESSING
    // ========================================================================
    // ch_input is already parsed + file()-checked by parseSamplesheet()
    // (meta = [id, tissue, lane, n_lane, is_bam]).
    PREPROCESSING (
        ch_input,
        ch_fasta,
        ch_fai,
        ch_dict,
        ch_bwa_index,
        ch_known_sites,
        ch_known_sites_tbi,
        ch_mills_clean,
        ch_mills_clean_tbi,
        PREPARE_INTERVALS.out.bqsr_intervals
    )
    ch_versions = ch_versions.mix(PREPROCESSING.out.versions)

    // ========================================================================
    // PHASE 2: SOMATIC CALLING
    // ========================================================================
    SOMATIC_CALLING (
        PREPROCESSING.out.bam_bai,
        ch_fasta,
        ch_fai,
        ch_dict,
        PREPARE_INTERVALS.out.calling_intervals,
        ch_clean_bed,
        ch_alu_bed,
        ch_pon_clean,
        ch_pon_clean_tbi,
        ch_gnomad_clean,
        ch_gnomad_clean_tbi,
        ch_contam_clean,
        ch_contam_clean_tbi
    )
    ch_versions = ch_versions.mix(SOMATIC_CALLING.out.versions)

    // ========================================================================
    ch_calls = SOMATIC_CALLING.out.vcf_tbi

    // ========================================================================
    // PHASE 2-CNV: COPY NUMBER (opt-in, --call_cnv, tosca_improved only)
    // ========================================================================
    // Entirely independent of the SNV/indel chain above -- runs on the same
    // post-BQSR CRAM, never touches ch_calls/the MAF. Not offered under
    // strict_gdc (GDC's somatic MAF workflow this mode replicates has no
    // CNV step) -- warn and skip rather than silently ignore the flag.
    // See modules/local/cnvkit/call/.
    if (params.call_cnv && params.calling_mode == 'strict_gdc') {
        log.warn "--call_cnv is not offered under --calling_mode strict_gdc (GDC's workflow has no CNV step) -- skipping."
    } else if (params.call_cnv) {
        CNVKIT_CALL(
            PREPROCESSING.out.bam_bai,
            ch_fasta,
            ch_fai,
            ch_clean_bed
        )
        ch_versions = ch_versions.mix(CNVKIT_CALL.out.versions)
    }

    // ========================================================================
    // PHASE 2A: ALIGNMENT-ARTIFACT REALIGNMENT FILTER (opt-in)
    // ========================================================================
    // GATK_FILTERALIGNMENTARTIFACTS realigns each candidate's supporting
    // reads against the whole genome and re-tags FILTER=alignment on a
    // mapping artifact Mutect2's own filters miss (pseudogenes, paralogs,
    // low-complexity flanks). SEQC2-validated: ~29:1 (FF) / ~38:1 (FFPE)
    // FP:TP among the calls it newly flags, and empirically zero additional
    // true positives lost once stacked after the POPAF>=6 mask (every true
    // positive it would have mis-flagged was already dropped by that mask).
    // GATK marks the tool EXPERIMENTAL. Default OFF for both calling_modes
    // since 2026-10-04 (was ON for tosca_improved) -- see main.nf's
    // effectiveFilterAlignmentArtifacts() for why; --filter_alignment_artifacts
    // true opts in. See docs/gdc-reproducibility.md.
    if (run_faa) {
        // Explicit meta-keyed join -- the module takes the VCF and the CRAM
        // as two separate queue-channel inputs, which Nextflow would
        // otherwise pair positionally (arrival order), not by sample. In a
        // multi-sample cohort the Mutect2->merge->filter chain and the
        // preprocessing chain can finish per-sample in different relative
        // order, which would silently realign sample A's VCF against sample
        // B's CRAM. Found 2026-10-16 during a pre-push pipeline review.
        ch_faa_input = ch_calls.join(PREPROCESSING.out.bam_bai)
            .multiMap { meta, vcf, tbi, cram, crai ->
                vcf_tbi   : tuple(meta, vcf, tbi)
                cram_crai : tuple(meta, cram, crai)
            }
        GATK_FILTERALIGNMENTARTIFACTS(
            ch_faa_input.vcf_tbi,
            ch_faa_input.cram_crai,
            ch_fasta,
            ch_fai,
            ch_dict,
            PREPARE_REFERENCES.out.bwa_img
        )
        ch_calls    = GATK_FILTERALIGNMENTARTIFACTS.out.vcf_tbi
        ch_versions = ch_versions.mix(GATK_FILTERALIGNMENTARTIFACTS.out.versions)
    }

    // ========================================================================
    // PHASE 2B: SECOND CALLER + TWO-CALLER CONSENSUS TAG (experiment)
    // ========================================================================
    // params.second_caller == 'lofreq': run LoFreq on the same post-BQSR CRAM
    // and tag every Mutect2 record LoFreq also called (allele-exact) with
    // INFO/CONFIRMED. The drop-to-consensus step is BCFTOOLS_POSTFILTER
    // (params.consensus_filter). See validation/consensus/.
    if (params.second_caller == 'lofreq') {
        LOFREQ_CALL(PREPROCESSING.out.bam_bai, ch_fasta, ch_fai, ch_clean_bed)
        ch_versions = ch_versions.mix(LOFREQ_CALL.out.versions)
        // Explicit meta-keyed join -- same reason as GATK_FILTERALIGNMENTARTIFACTS
        // above: two independent per-sample queue channels (Mutect2 chain vs.
        // LoFreq) would otherwise be paired positionally, not by sample.
        ch_consensus_input = ch_calls.join(LOFREQ_CALL.out.vcf_tbi)
            .multiMap { meta, vcf, tbi, vcf2, tbi2 ->
                calls  : tuple(meta, vcf, tbi)
                lofreq : tuple(meta, vcf2, tbi2)
            }
        CONSENSUS_TAG(ch_consensus_input.calls, ch_consensus_input.lofreq)
        ch_calls    = CONSENSUS_TAG.out.vcf_tbi
        ch_versions = ch_versions.mix(CONSENSUS_TAG.out.versions)
    }

    // ========================================================================
    // PHASE 2C: HOTSPOT RESCUE (clinical -- --hotspot_rescue / --clinical)
    // ========================================================================
    // Tag every candidate (PASS or not) at a curated pathogenic/oncogenic
    // position with INFO/HOTSPOT; POSTFILTER then never drops it and
    // TOSCA_TIER puts it top. Default source = ClinVar P/LP + Oncogenic;
    // override with --hotspot_vcf. See modules/local/hotspot_rescue/ + main.nf.
    if (params.clinical || params.hotspot_rescue) {
        ch_hotspot_user = params.hotspot_vcf ? Channel.fromPath(params.hotspot_vcf, checkIfExists: true).first()
                                             : Channel.value(file('NO_FILE'))
        ch_hotspot_user_src = Channel.value(params.hotspot_vcf ? params.hotspot_vcf.toString() : 'NO_FILE')
        PREPARE_HOTSPOTS(Channel.value(params.clinvar_url), ch_hotspot_user, ch_hotspot_user_src)
        ch_versions = ch_versions.mix(PREPARE_HOTSPOTS.out.versions)
        HOTSPOT_RESCUE(ch_calls, PREPARE_HOTSPOTS.out.tab)
        ch_calls    = HOTSPOT_RESCUE.out.vcf_tbi
        ch_versions = ch_versions.mix(HOTSPOT_RESCUE.out.versions)
    }

    // ========================================================================
    // PHASE 2D: gnomAD v4 SUPPLEMENTARY MASK (external, --gnomad_v4_mask)
    // ========================================================================
    // Adds INFO/GNOMAD4_AF on top of Mutect2's own (2017-resource-based)
    // calling and filtering -- never touches Mutect2's own POPAF/calling, so
    // it can only catch additional FPs, never regress recall. See
    // modules/local/custom/gnomad_v4_mask/ and
    // docs/next-accuracy-frontiers-2026-09.md §2c. tosca_improved DEFAULT
    // since 2026-09-21 (SEQC2-validated positive on both tissues, zero TP
    // cost) when the joint resource exists locally -- see gnomad_v4_mask_on
    // above.
    if (gnomad_v4_mask_on) {
        // PREPARE_REFERENCES.out.gnomad_v4_mask is a 1-item placeholder
        // ([NO_FILE, NO_FILE]) whenever no real resource was found/fetched
        // -- filter it out so GNOMAD_V4_MASK gets a 0-item second input in
        // that case and simply never executes (0 combinations), rather
        // than running against a literal nonexistent "NO_FILE" path.
        ch_gnomad_v4_mask_real = PREPARE_REFERENCES.out.gnomad_v4_mask
            .filter { gfile, gtbi -> gfile.name != 'NO_FILE' }

        GNOMAD_V4_MASK(
            ch_calls,
            ch_gnomad_v4_mask_real
        )
        ch_versions = ch_versions.mix(GNOMAD_V4_MASK.out.versions)

        // Fall back to the pre-mask calls (by meta.id) for any sample
        // GNOMAD_V4_MASK didn't produce output for -- i.e. every sample,
        // whenever the resource channel above was empty.
        ch_calls_masked = GNOMAD_V4_MASK.out.vcf.join(GNOMAD_V4_MASK.out.tbi)
        ch_masked_flag  = ch_calls_masked.map { meta, v, t -> [meta, true] }
        ch_calls = ch_calls_masked.mix(
            ch_calls.join(ch_masked_flag, remainder: true)
                .filter { meta, v, t, flag -> flag == null }
                .map { meta, v, t, flag -> [meta, v, t] }
        )
    }

    // ========================================================================
    // PHASE 2E: ClinVar BENIGN MASK (external, --clinvar_benign_mask)
    // ========================================================================
    // Adds INFO/CLINVAR_BENIGN on top of Mutect2's own calling/filtering --
    // curation-based (not frequency-based), so it catches a ClinVar-curated
    // benign variant even when rare/private in gnomAD. Idea from Del Corvo
    // et al. 2022 ("TOSCA: an automated Tumor Only Somatic CAlling
    // workflow"). Opt-in only, not yet SEQC2-validated. See
    // modules/local/clinvar_benign_mask/ and
    // docs/next-accuracy-frontiers-2026-09.md.
    if (params.clinvar_benign_mask) {
        PREPARE_CLINVAR_BENIGN(Channel.value(params.clinvar_url))
        ch_versions = ch_versions.mix(PREPARE_CLINVAR_BENIGN.out.versions)
        CLINVAR_BENIGN_MASK(
            ch_calls,
            PREPARE_CLINVAR_BENIGN.out.tab
        )
        ch_calls    = CLINVAR_BENIGN_MASK.out.vcf.join(CLINVAR_BENIGN_MASK.out.tbi)
        ch_versions = ch_versions.mix(CLINVAR_BENIGN_MASK.out.versions)
    }

    // ========================================================================
    // PHASE 3: CUSTOM SYSTEMATIC NOISE FILTERING (SOFT TAGGING)
    // ========================================================================
    // --apply_custom_snb = tag only; --snb_filter vaf|all also implies the tag
    // (BCFTOOLS_POSTFILTER then drops the matches). Either flag runs this.
    if (params.apply_custom_snb || snb_mode) {
        BCFTOOLS_ANNOTATE (
            ch_calls,
            ch_snb_vcf
        )
        ch_vcf_tbi_for_vep = BCFTOOLS_ANNOTATE.out.vcf.join(BCFTOOLS_ANNOTATE.out.tbi)
        ch_versions        = ch_versions.mix(BCFTOOLS_ANNOTATE.out.versions)
    } else {
        ch_vcf_tbi_for_vep = ch_calls
    }

    // ========================================================================
    // PHASE 3B: POST-FilterMutectCalls MASKING + CLINICAL TIERING
    // ========================================================================
    // Adds INFO/TOSCA_TIER always; hard-removes gnomAD-common calls (POPAF<2,
    // SEQC2-validated 0 TP lost / F1 +2.9 pt), SNB / unconfirmed matches when
    // asked -- but never a HOTSPOT, and only TAGS (no drop) under
    // --report_all_tiers / --clinical. See modules/local/bcftools/postfilter/.
    if (!params.skip_common_variant_filter || params.snb_filter || params.consensus_filter ||
        params.clinical || params.hotspot_rescue || params.report_all_tiers || gnomad_v4_mask_on ||
        params.clinvar_benign_mask) {
        BCFTOOLS_POSTFILTER(ch_vcf_tbi_for_vep)
        ch_vcf_tbi_for_vep = BCFTOOLS_POSTFILTER.out.vcf_tbi
        ch_versions        = ch_versions.mix(BCFTOOLS_POSTFILTER.out.versions)
    }

    // ========================================================================
    // PHASE 4: FUNCTIONAL ANNOTATION (VEP) AND MAF GENERATION (VCF2MAF)
    // ========================================================================
    ch_vcf2maf_fasta = ch_fasta.map{ f -> [ [id:'ref_fasta'], f ] }
    // .first(): combine() yields a queue channel, which VCF2MAF would consume
    // on its first sample -- every other sample in the run then silently
    // never gets a MAF. A value channel is re-read for each sample.
    ch_vcf2maf_dict  = ch_fai.combine(ch_dict).first().map{ fai, dict -> [ [id:'ref_dict'], fai, dict ] }

    // VEP cache: picked by params.annotation_mode -- 'gdc' (release-104
    // gene model, matches the SEQC2 validation and is closest to GDC DR45)
    // or 'latest' (release-116, GENCODE 50 + gnomAD v4.1 + current ClinVar +
    // MANE v1.5). See nextflow.config / docs/gdc-reproducibility.md.
    // Delivered as a pre-built GHCR bundle (refs_source == 'ghcr') or the
    // Ensembl FTP tarball (refs_source == 'url'). Both yield a directory
    // rooted at homo_sapiens/<release>_GRCh38/, consumed as --dir_cache.
    // Kept out of PREPARE_REFERENCES so the opt-in build_pon path never
    // pulls the VEP cache.
    assert params.annotation_mode in ['gdc', 'latest'] : "annotation_mode must be 'gdc' or 'latest'"
    def vep_tag = params.annotation_mode == 'latest' ? params.refs_vep_latest_tag : params.refs_vep_gdc_tag
    def vep_url = params.annotation_mode == 'latest' ? params.vep_latest_url      : params.vep_gdc_url
    // storeDir key MUST carry the cache version: the 104 and 116 caches both
    // extract to homo_sapiens/<release>_GRCh38/, so a shared 'vep' subdir
    // makes a prior gdc (104) run's cache satisfy a later latest (116) run's
    // storeDir -- VEP then fails "No cache found for version 116".
    def vep_cache_ver = params.annotation_mode == 'latest' ? params.vep_latest_cache_version : params.vep_gdc_cache_version
    if (params.refs_source == 'ghcr') {
        FETCH_VEP_BUNDLE(
            Channel.value("${params.refs_registry}/${vep_tag}"),
            Channel.value("vep-${vep_cache_ver}")
        )
        ch_vep_cache = FETCH_VEP_BUNDLE.out.dir
        ch_versions  = ch_versions.mix(FETCH_VEP_BUNDLE.out.versions)
    } else {
        PREPARE_VEP_CACHE(Channel.value(vep_url))
        ch_vep_cache = PREPARE_VEP_CACHE.out.cache
        ch_versions  = ch_versions.mix(PREPARE_VEP_CACHE.out.versions)
    }

    // Run VEP on the (filtered [, annotated]) somatic calls before formatting to MAF
    ENSEMBL_VEP (
        ch_vcf_tbi_for_vep,
        ch_vcf2maf_fasta,
        ch_vep_cache
    )
    ch_versions = ch_versions.mix(ENSEMBL_VEP.out.versions)

    VCF2MAF (
        ENSEMBL_VEP.out.vcf,
        ch_vcf2maf_fasta,
        ch_vcf2maf_dict
    )
    ch_versions = ch_versions.mix(VCF2MAF.out.versions)
    
    // ========================================================================
    // PHASE 5: MULTIQC (QUALITY CONTROL)
    // ========================================================================
    ch_multiqc_files = Channel.empty()  

    ch_collated_versions = ch_versions.unique().collectFile(name: 'collated_versions.yml')
    ch_multiqc_files     = ch_multiqc_files.mix(ch_collated_versions)

    ch_multiqc_files = ch_multiqc_files.mix( PREPROCESSING.out.picard_metrics.map { meta, log -> log } )    

    ch_multiqc_files = ch_multiqc_files.mix( SOMATIC_CALLING.out.mutect2_stats.map { meta, log -> log } )
    ch_multiqc_files = ch_multiqc_files.mix( SOMATIC_CALLING.out.contamination.map { meta, log -> log } )

    MULTIQC (
        ch_multiqc_files.collect()
    )

    // ========================================================================
    // WORKFLOW OUTPUT EMISSION
    // ========================================================================
    emit:
    maf            = VCF2MAF.out.maf
    multiqc_report = MULTIQC.out.report
    versions       = ch_versions
}
