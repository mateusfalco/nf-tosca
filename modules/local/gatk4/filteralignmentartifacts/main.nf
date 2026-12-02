// modules/local/gatk4/filteralignmentartifacts/main.nf
//
// GATK4's FilterAlignmentArtifacts: realigns the reads supporting each
// Mutect2 candidate against the whole genome (via the BWA-mem index image)
// and re-tags a call FILTER=alignment when a read maps better elsewhere --
// catches mapping/multi-mapping artifacts (pseudogenes, paralogs, low-
// complexity flanks) that Mutect2's own read-based filters don't model.
//
// Marked EXPERIMENTAL by GATK itself. SEQC2-validated here anyway: on
// HCC1395, of the PASS calls it newly flags, ~29:1 (FF) / ~38:1 (FFPE) are
// false positives to true positives -- and empirically it costs ZERO
// additional true positives once stacked after the POPAF>=6 mask (every
// true positive it would have mis-flagged was already dropped by that
// mask on its own). Runs on the post-BQSR CRAM/BAM already used for
// calling -- no extra alignment step.
//
// --dont-skip-filtered-variants true: GATK's own default (false) silently
// EXCLUDES every already-non-PASS record from the output VCF entirely
// (confirmed empirically: a 484-record/171-PASS input became a
// 171-record output with the default). Every other step in this pipeline
// keeps every record (soft-masking rather than dropping, see
// BCFTOOLS_POSTFILTER) so that germline/low_conf/rejected-tier calls are
// never silently lost before the tiering step gets to see them; passing
// true here keeps this opt-in filter consistent with that -- GATK retains
// (and also realigns/reconsiders) every record instead of only the PASS
// ones.
process GATK_FILTERALIGNMENTARTIFACTS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple val(meta2), path(cram), path(crai)
    path fasta
    path fai
    path dict
    path bwa_img

    output:
    tuple val(meta), path("*.faa.vcf.gz"), path("*.faa.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    gatk FilterAlignmentArtifacts \\
        -R ${fasta} \\
        -V ${vcf} \\
        -I ${cram} \\
        --bwa-mem-index-image ${bwa_img} \\
        --dont-skip-filtered-variants true \\
        -O ${prefix}.faa.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | grep -i version | sed 's/.*(GATK) v//')
    END_VERSIONS
    """
}
