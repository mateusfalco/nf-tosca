// subworkflows/local/build_pon.nf
//
// Opt-in: builds a custom Panel of Normals (PoN) from a user-supplied set
// of normal-sample FASTQs, following GATK's standard PoN recipe (per-sample
// Mutect2 in PoN-training mode -> GenomicsDBImport -> CreateSomaticPanelOfNormals).
// Never invoked by TOSCA's default entry point -- only via
// `nextflow run main.nf --mode build_pon` (see main.nf; Nextflow's strict
// parser no longer supports selecting a named workflow via `-entry`, so
// this is a param-gated branch inside the single default `workflow {}`
// instead of a second top-level named workflow). Reuses the same
// alignment/BQSR path
// (PREPARE_REFERENCES/PREPARE_INTERVALS/PREPROCESSING) the default
// workflow uses, for consistency, and the same ref_cache_dir so any
// reference already fetched/sanitized for a normal TOSCA run (dbSNP, the
// default PoN, gnomAD, contamination VCF, Mills) is reused here too rather
// than re-fetched.
//
// Design rationale, and why including a sample already used elsewhere
// (e.g. as a matched normal in a separate paired-mode comparison) is not
// circular, are documented in validation/docs/METHODOLOGY.md's "Panel of
// Normals" section -- read that before changing this file's behavior.

include { PREPARE_REFERENCES }               from './prepare_references'
include { PREPARE_INTERVALS  }               from './prepare_intervals'
include { PREPROCESSING      }               from './preprocessing'
include { GATK_MUTECT2_PON }                 from '../../modules/local/gatk4/mutect2_pon/main'
include { GATK_MERGEVCFS as GATK_MERGEVCFS_PON } from '../../modules/local/gatk4/mergevcfs/main'
include { GATK_GENOMICSDBIMPORT }            from '../../modules/local/gatk4/genomicsdbimport/main'
include { GATK_CREATESOMATICPANELOFNORMALS } from '../../modules/local/gatk4/createsomaticpanelofnormals/main'

workflow BUILD_PON_SUBWORKFLOW {
    take:
    ch_input          // channel: tuple val(meta), path(reads) -- normal samples only
    ch_fasta_url      // channel: val  (params.fasta_url; PREPARE_REFERENCES resolves the FASTA)
    ch_dbsnp_url      // channel: val
    ch_pon_url        // channel: val -- unused by PoN-building itself; PREPARE_REFERENCES
    ch_pon_tbi_url    // channel: val    requires it, storeDir-cached so free if already fetched
    ch_gnomad_url     // channel: val
    ch_gnomad_tbi_url // channel: val
    ch_contam_url     // channel: val -- unused by PoN-building itself; see ch_pon_url note
    ch_contam_tbi_url // channel: val
    ch_mills_url      // channel: val
    ch_mills_tbi_url  // channel: val

    main:
    ch_versions = Channel.empty()

    if (!params.target_bed) {
        error "BUILD_PON requires --target_bed (GenomicsDBImport needs an interval file; this subworkflow doesn't attempt a whole-genome fallback)."
    }
    ch_target_bed = Channel.fromPath(params.target_bed, checkIfExists: true).first()

    // ========================================================================
    // Reuse the exact same reference-prep and interval-scatter machinery the
    // default TOSCA workflow uses -- zero divergence in how references are
    // sanitized or how shards are computed.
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

    ch_known_sites     = PREPARE_REFERENCES.out.dbsnp.map { it[0] }
    ch_known_sites_tbi = PREPARE_REFERENCES.out.dbsnp.map { it[1] }
    ch_mills_clean     = PREPARE_REFERENCES.out.mills.map { it[0] }
    ch_mills_clean_tbi = PREPARE_REFERENCES.out.mills.map { it[1] }
    ch_gnomad_clean     = PREPARE_REFERENCES.out.gnomad.map { it[0] }
    ch_gnomad_clean_tbi = PREPARE_REFERENCES.out.gnomad.map { it[1] }

    def effective_scatter_count = params.scatter_count ?: Math.max(1, ((params.max_cpus ?: nextflow.util.SysHelper.getAvailCpus()) as int).intdiv(2))
    PREPARE_INTERVALS(
        ch_fasta,
        ch_fai,
        ch_dict,
        ch_clean_bed,
        effective_scatter_count
    )
    ch_versions = ch_versions.mix(PREPARE_INTERVALS.out.versions)

    // ========================================================================
    // Align + dedup + BQSR every normal, exactly like a default TOSCA run
    // would for any sample -- one Nextflow invocation, all normals
    // interleaved by the scheduler rather than run one-at-a-time.
    // ========================================================================
    // ch_input is already parsed + file()-checked by parseSamplesheet()
    PREPROCESSING(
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
    // GATK's standard PoN recipe: per-sample, per-shard Mutect2 in
    // PoN-training mode -> per-sample merge -> combine into one
    // GenomicsDB workspace -> CreateSomaticPanelOfNormals.
    // ========================================================================
    ch_mutect2_pon_shards = PREPROCESSING.out.bam_bai.combine(PREPARE_INTERVALS.out.calling_intervals)

    GATK_MUTECT2_PON(
        ch_mutect2_pon_shards,
        ch_fasta,
        ch_fai,
        ch_dict
    )
    ch_versions = ch_versions.mix(GATK_MUTECT2_PON.out.versions)

    GATK_MERGEVCFS_PON(GATK_MUTECT2_PON.out.vcf.groupTuple())
    ch_versions = ch_versions.mix(GATK_MERGEVCFS_PON.out.versions)

    ch_pon_input_vcfs = GATK_MERGEVCFS_PON.out.vcf_tbi.map { meta, vcf, tbi -> vcf }.collect()
    ch_pon_input_tbis = GATK_MERGEVCFS_PON.out.vcf_tbi.map { meta, vcf, tbi -> tbi }.collect()

    GATK_GENOMICSDBIMPORT(
        ch_pon_input_vcfs,
        ch_pon_input_tbis,
        ch_clean_bed,
        ch_fasta,
        ch_fai,
        ch_dict
    )
    ch_versions = ch_versions.mix(GATK_GENOMICSDBIMPORT.out.versions)

    GATK_CREATESOMATICPANELOFNORMALS(
        GATK_GENOMICSDBIMPORT.out.genomicsdb,
        ch_fasta,
        ch_fai,
        ch_dict,
        ch_gnomad_clean,
        ch_gnomad_clean_tbi
    )
    ch_versions = ch_versions.mix(GATK_CREATESOMATICPANELOFNORMALS.out.versions)

    emit:
    pon_vcf  = GATK_CREATESOMATICPANELOFNORMALS.out.vcf
    pon_tbi  = GATK_CREATESOMATICPANELOFNORMALS.out.tbi
    versions = ch_versions
}
