// modules/local/gatk4/genomicsdbimport/main.nf
//
// Combines every normal sample's per-sample Mutect2 PoN-training VCF
// (GATK_MUTECT2_PON) into one GenomicsDB workspace -- the required input
// format for CreateSomaticPanelOfNormals. Part of the opt-in BUILD_PON
// subworkflow only; never used by the frozen tumor-calling path.
//
// Requires an interval file (--target_bed): this module doesn't attempt a
// whole-genome fallback, since BUILD_PON is designed for the same WES use
// case as the rest of this pipeline.

process GATK_GENOMICSDBIMPORT {
    tag "pon_genomicsdb"
    label 'process_medium'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    path vcfs
    path tbis
    path target_bed
    path fasta
    path fai
    path dict

    output:
    path "pon_genomicsdb", emit: genomicsdb
    path "versions.yml"  , emit: versions

    script:
    def input_cmd = vcfs.collect { "-V ${it}" }.join(' ')
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    gatk --java-options "-Xmx${avail_mem}M" GenomicsDBImport \\
        -R ${fasta} \\
        ${input_cmd} \\
        -L ${target_bed} \\
        --merge-input-intervals \\
        --genomicsdb-workspace-path pon_genomicsdb

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
