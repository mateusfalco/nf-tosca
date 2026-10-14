// subworkflows/local/preprocessing.nf

include { BIOBAMBAM2_BAMTOFASTQ  } from '../../modules/local/biobambam2/bamtofastq/main'
include { BWA_MEM_SORT           } from '../../modules/local/bwa/mem_sort/main'
include { SAMTOOLS_MERGE_LANES   } from '../../modules/local/samtools/merge_lanes/main'
include { PICARD_MARKDUPLICATES  } from '../../modules/local/picard/markduplicates/main'
include { GATK_BASERECALIBRATOR  } from '../../modules/local/gatk4/baserecalibrator/main'
include { GATK_GATHERBQSRREPORTS } from '../../modules/local/gatk4/gatherbqsrreports/main'
include { GATK_APPLYBQSR         } from '../../modules/local/gatk4/applybqsr/main'
include { SAMTOOLS_MERGE_SORT    } from '../../modules/local/samtools/merge_sort/main'

workflow PREPROCESSING {
    take:
    ch_input          // tuple val(meta), path(reads)
    fasta             // path(fasta)
    fai               // path(fai)
    dict              // path(dict)
    bwa_index         // path(bwa_index)
    known_sites       // path(vcf)
    known_sites_tbi   // path(tbi)
    mills_known_sites     // path(vcf) - Mills & 1000G gold-standard indels, BQSR known-sites
    mills_known_sites_tbi // path(tbi)
    bqsr_intervals    // channel: path(interval_shard) - always whole-genome, see prepare_intervals.nf

    main:
    ch_versions = Channel.empty()

    // ========================================================================
    // BLOCK 1: INPUT ROUTING  (BAM row -> FASTQ; FASTQ row passes through)
    // meta = [id, tissue, lane, n_lane, is_bam]  (one item per samplesheet row)
    // ========================================================================
    ch_input.branch { meta, reads ->
        bam:   meta.is_bam
        fastq: true
    }.set { ch_branched_input }

    BIOBAMBAM2_BAMTOFASTQ( ch_branched_input.bam.map { meta, reads -> [ meta, reads[0] ] } )
    ch_versions = ch_versions.mix(BIOBAMBAM2_BAMTOFASTQ.out.versions)

    // both branches now yield [meta, [R1, R2]]
    ch_all_fastqs = ch_branched_input.fastq.mix(BIOBAMBAM2_BAMTOFASTQ.out.fastq)

    // ========================================================================
    // BLOCK 2: ALIGNMENT  (per samplesheet row = per lane)
    // ========================================================================
    ch_bwa_index = bwa_index.map { idx -> [ [id:'bwa_index'], idx ] }
    ch_bwa_fasta = fasta.map { fa -> [ [id:'fasta'], fa ] }

    BWA_MEM_SORT(
        ch_all_fastqs.map { meta, reads -> [ meta, reads[0], reads[1] ] },
        ch_bwa_index,
        ch_bwa_fasta
    )
    ch_versions = ch_versions.mix(BWA_MEM_SORT.out.versions)

    // ========================================================================
    // BLOCK 2b: COLLAPSE LANES -> one BAM per sample
    // GDC order: align per read-group -> merge -> MarkDuplicates on the union
    // (so cross-lane duplicates are caught). groupKey lets groupTuple emit a
    // sample as soon as all its lanes are aligned, not at channel end.
    // ========================================================================
    ch_by_sample = BWA_MEM_SORT.out.bam_bai
        .map { meta, bam, bai -> [ groupKey(meta.subMap('id','tissue'), meta.n_lane), bam ] }
        .groupTuple()
        .map { key, bams -> [ [ id: key.id, tissue: key.tissue ], bams.sort { it.name } ] }

    ch_by_sample.branch { meta, bams ->
        single: bams.size() == 1
        multi:  true
    }.set { ch_lanes }

    SAMTOOLS_MERGE_LANES( ch_lanes.multi )
    ch_versions = ch_versions.mix(SAMTOOLS_MERGE_LANES.out.versions)

    ch_aligned = ch_lanes.single.map { meta, bams -> [ meta, bams[0] ] }
        .mix( SAMTOOLS_MERGE_LANES.out.bam )

    // ========================================================================
    // BLOCK 3: MarkDuplicates (on the full sample -- all lanes together)
    // ========================================================================
    PICARD_MARKDUPLICATES( ch_aligned )
    ch_versions = ch_versions.mix(PICARD_MARKDUPLICATES.out.versions)

    // ========================================================================
    // BLOCO 4: BQSR (SCATTER/GATHER ACROSS WHOLE-GENOME INTERVAL SHARDS)
    // ========================================================================

    // Fan out: one (meta, bam, bai, interval_shard) tuple per sample x shard.
    // Reused below for both BaseRecalibrator and ApplyBQSR so bqsr_intervals
    // is only consumed once.
    ch_bqsr_shards = PICARD_MARKDUPLICATES.out.bam.combine(bqsr_intervals)

    GATK_BASERECALIBRATOR(
        ch_bqsr_shards,
        fasta,
        fai,
        dict,
        known_sites,
        known_sites_tbi,
        mills_known_sites,
        mills_known_sites_tbi
    )
    ch_versions = ch_versions.mix(GATK_BASERECALIBRATOR.out.versions)

    // Gather per-shard recal tables into one table per sample
    GATK_GATHERBQSRREPORTS(
        GATK_BASERECALIBRATOR.out.table.groupTuple()
    )
    ch_versions = ch_versions.mix(GATK_GATHERBQSRREPORTS.out.versions)

    // Fan out again for ApplyBQSR: attach the sample's merged table to every
    // one of its shards (keyed cross-join on meta).
    ch_apply_shards = ch_bqsr_shards.combine(GATK_GATHERBQSRREPORTS.out.table, by: 0)

    GATK_APPLYBQSR(
        ch_apply_shards,
        fasta,
        fai,
        dict
    )
    ch_versions = ch_versions.mix(GATK_APPLYBQSR.out.versions)

    // Gather recalibrated BAM shards back into one coordinate-sorted,
    // indexed CRAM per sample (order-independent: samtools sort re-sorts).
    SAMTOOLS_MERGE_SORT(
        GATK_APPLYBQSR.out.bam.groupTuple(),
        fasta,
        fai
    )
    ch_versions = ch_versions.mix(SAMTOOLS_MERGE_SORT.out.versions)

    emit:
    // Note: the final "bam" here is actually a CRAM (see SAMTOOLS_MERGE_SORT) --
    // kept the same emit names since downstream GATK tools read either format
    // transparently as long as the reference (-R) is available.
    ready_bam = SAMTOOLS_MERGE_SORT.out.bam_bai.map { meta, bam, bai -> [ meta, bam ] }
    ready_bai = SAMTOOLS_MERGE_SORT.out.bam_bai.map { meta, bam, bai -> [ meta, bai ] }
    bam_bai   = SAMTOOLS_MERGE_SORT.out.bam_bai
    versions  = ch_versions

    picard_metrics = PICARD_MARKDUPLICATES.out.metrics
}
