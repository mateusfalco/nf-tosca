// subworkflows/local/prepare_intervals.nf
//
// Builds the two interval-scatter contexts used to parallelize otherwise
// single-threaded GATK steps across genomic shards:
//   - calling_intervals: target_bed-derived (WES) or whole-genome (WGS).
//     Used for scattered Mutect2.
//   - bqsr_intervals: always whole-genome, regardless of target_bed, so
//     BaseRecalibrator/ApplyBQSR still cover every read in the BAM
//     (including off-target reads for WES) once gathered back together.

include { GATK_SPLITINTERVALS as SPLIT_CALLING_INTERVALS } from '../../modules/local/gatk4/splitintervals/main'
include { GATK_SPLITINTERVALS as SPLIT_BQSR_INTERVALS    } from '../../modules/local/gatk4/splitintervals/main'

workflow PREPARE_INTERVALS {
    take:
    fasta         // path(fasta)
    fai           // path(fai)
    dict          // path(dict)
    target_bed    // path(bed) or [] for WGS
    scatter_count // val

    main:
    ch_versions = Channel.empty()

    SPLIT_CALLING_INTERVALS(
        Channel.value('calling_intervals'),
        fasta,
        fai,
        dict,
        target_bed,
        scatter_count
    )
    ch_versions = ch_versions.mix(SPLIT_CALLING_INTERVALS.out.versions)

    SPLIT_BQSR_INTERVALS(
        Channel.value('bqsr_intervals'),
        fasta,
        fai,
        dict,
        Channel.value([]), // always whole-genome, ignore target_bed
        scatter_count
    )
    ch_versions = ch_versions.mix(SPLIT_BQSR_INTERVALS.out.versions)

    emit:
    calling_intervals = SPLIT_CALLING_INTERVALS.out.intervals.flatten()
    bqsr_intervals    = SPLIT_BQSR_INTERVALS.out.intervals.flatten()
    versions          = ch_versions
}
