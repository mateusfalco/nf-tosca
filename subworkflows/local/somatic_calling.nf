// subworkflows/local/somatic_calling.nf

include { GATK_MUTECT2                   } from '../../modules/local/gatk4/mutect2/main'
include { GATK_MERGEVCFS                 } from '../../modules/local/gatk4/mergevcfs/main'
include { GATK_MERGEMUTECTSTATS          } from '../../modules/local/gatk4/mergemutectstats/main'
include { GATK_GETPILEUPSUMMARIES        } from '../../modules/local/gatk4/getpileupsummaries/main'
include { GATK_CALCULATECONTAMINATION    } from '../../modules/local/gatk4/calculatecontamination/main'
include { GATK_LEARNREADORIENTATIONMODEL } from '../../modules/local/gatk4/learnreadorientationmodel/main'
include { GATK_FILTERMUTECTCALLS         } from '../../modules/local/gatk4/filtermutectcalls/main'

workflow SOMATIC_CALLING {
    take:
    bam_ch            // tuple val(meta), path(bam), path(bai)

    // References as Value Channels (raw paths)
    fasta             // path(fasta)
    fai               // path(fai)
    dict              // path(dict)
    calling_intervals // channel: path(interval_shard) - target_bed-derived (WES) or whole-genome (WGS), see prepare_intervals.nf
    target_bed        // path(bed) - or [] for WGS; still used unscattered by GATK_GETPILEUPSUMMARIES
    alu_bed           // path(bed) - Hard masking for systematic artifacts
    pon               // path(pon_vcf)
    pon_idx           // path(pon_idx)
    gnomad            // path(gnomad_vcf)
    gnomad_idx        // path(gnomad_idx)
    contam_vcf        // path(contam_vcf)
    contam_vcf_idx    // path(contam_idx)

    main:
    ch_versions = Channel.empty()

    // ========================================================================
    // BLOCK 1: PARALLEL EXECUTION
    // ========================================================================

    // 1A. Variant Calling, scattered across calling_intervals shards
    ch_mutect2_shards = bam_ch.combine(calling_intervals)

    GATK_MUTECT2(
        ch_mutect2_shards,
        fasta,
        fai,
        dict,
        alu_bed,
        pon,
        pon_idx,
        gnomad,
        gnomad_idx
    )
    ch_versions = ch_versions.mix(GATK_MUTECT2.out.versions)

    // Gather scattered VCFs and stats back into one per sample
    GATK_MERGEVCFS(GATK_MUTECT2.out.vcf.groupTuple())
    ch_versions = ch_versions.mix(GATK_MERGEVCFS.out.versions)

    GATK_MERGEMUTECTSTATS(GATK_MUTECT2.out.stats.groupTuple())
    ch_versions = ch_versions.mix(GATK_MERGEMUTECTSTATS.out.versions)

    // 1B. Pileup Extraction for Contamination Assessment (kept unscattered:
    // only ~3.7% of total pipeline time, not worth the added complexity)
    GATK_GETPILEUPSUMMARIES(
        bam_ch,
        fasta,
        fai,
        dict,
        contam_vcf,
        contam_vcf_idx,
        target_bed
    )
    ch_versions = ch_versions.mix(GATK_GETPILEUPSUMMARIES.out.versions)


    // ========================================================================
    // BLOCK 2: SEQUENTIAL AND CONDITIONAL PROCESSING (FFPE SUPPORT)
    // ========================================================================

    // 2A. Mathematical contamination calculation (outputs contamination & segmentation tables)
    GATK_CALCULATECONTAMINATION(
        GATK_GETPILEUPSUMMARIES.out.pileup
    )
    ch_versions = ch_versions.mix(GATK_CALCULATECONTAMINATION.out.versions)

    // Synchronize base outputs required by FilterMutectCalls
    ch_filter_base = GATK_MERGEVCFS.out.vcf_tbi
        .join(GATK_MERGEMUTECTSTATS.out.stats)
        .join(GATK_CALCULATECONTAMINATION.out.contamination)
        .join(GATK_CALCULATECONTAMINATION.out.segmentation)

    // 2B. Read Orientation Model (Artifact mitigation)
    //  - tissue_type == 'FFPE': the formalin C>T/G>A deamination artifact.
    //  - calling_mode == 'strict_gdc': GDC runs LearnReadOrientationModel on
    //    every sample regardless of tissue (see docs/gdc-reproducibility.md 6a).
    //    'tosca_improved' skips it for FF (negligible orientation bias, and
    //    the SEQC2 FF validation was run without it).
    if (params.tissue_type == 'FFPE' || params.calling_mode == 'strict_gdc') {
        // Mutect2 now runs per shard, so gather all of a sample's f1r2
        // shards and pass them all to LearnReadOrientationModel at once.
        GATK_LEARNREADORIENTATIONMODEL(GATK_MUTECT2.out.f1r2.groupTuple())
        ch_versions = ch_versions.mix(GATK_LEARNREADORIENTATIONMODEL.out.versions)

        // For FFPE, ob_priors is generated, perform standard join
        ch_filter_input = ch_filter_base.join(GATK_LEARNREADORIENTATIONMODEL.out.artifact_prior)
    } else {
        // For Fresh Frozen (FF), inject an empty list '[]' manually into the tuple
        ch_filter_input = ch_filter_base.map { meta, vcf, tbi, stats, contam, seg ->
            [ meta, vcf, tbi, stats, contam, seg, [] ]
        }
    }

    // ========================================================================
    // BLOCK 3: FINAL FILTERING
    // ========================================================================

    // Signature: Consolidated tuple, fasta, fai, dict
    GATK_FILTERMUTECTCALLS(
        ch_filter_input,
        fasta,
        fai,
        dict
    )
    ch_versions = ch_versions.mix(GATK_FILTERMUTECTCALLS.out.versions)

    emit:
    // Map the [meta, vcf, tbi] tuple, separating files for external downstream usage
    vcf      = GATK_FILTERMUTECTCALLS.out.vcf_tbi.map { meta, vcf, tbi -> [ meta, vcf ] }
    vcf_idx  = GATK_FILTERMUTECTCALLS.out.vcf_tbi.map { meta, vcf, tbi -> [ meta, tbi ] }

    // Export the complete tuple for robustness
    vcf_tbi  = GATK_FILTERMUTECTCALLS.out.vcf_tbi

    versions = ch_versions

    mutect2_stats = GATK_MERGEMUTECTSTATS.out.stats
    contamination = GATK_CALCULATECONTAMINATION.out.contamination

}
