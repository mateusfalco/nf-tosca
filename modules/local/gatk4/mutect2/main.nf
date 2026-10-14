// modules/local/gatk4/mutect2/main.nf

process GATK_MUTECT2 {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(bam), path(bai), path(interval_shard)
    path fasta
    path fai
    path dict
    path alu_bed
    path pon_vcf
    path pon_idx
    path gnomad_vcf
    path gnomad_idx

    output:
    tuple val(meta), path("*.vcf.gz")       , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi")   , emit: tbi
    tuple val(meta), path("*.vcf.gz.stats") , emit: stats
    tuple val(meta), path("*.f1r2.tar.gz")  , emit: f1r2
    path "versions.yml"                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Shard-unique filename: multiple shards for the same sample must not
    // collide when staged together for GATK_MERGEVCFS/GATK_MERGEMUTECTSTATS.
    def shard = interval_shard.baseName

    // Conditionals adjusted to handle empty lists (Channel.value([])) gracefully
    def exclude_cmd   = alu_bed && alu_bed.name != '[]' ? "-XL ${alu_bed}" : ""
    def pon_cmd       = pon_vcf && pon_vcf.name != '[]' ? "--panel-of-normals ${pon_vcf}" : ""
    def gnomad_cmd    = gnomad_vcf && gnomad_vcf.name != '[]' ? "--germline-resource ${gnomad_vcf}" : ""

    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    gatk --java-options "-Xmx${avail_mem}M" Mutect2 \\
        -R ${fasta} \\
        -I ${bam} \\
        --native-pair-hmm-threads ${task.cpus} \\
        -L ${interval_shard} \\
        --interval-padding 100 \\
        ${exclude_cmd} \\
        ${pon_cmd} \\
        ${gnomad_cmd} \\
        ${args} \\
        -O ${prefix}.${shard}.somatic_unfiltered.vcf.gz \\
        --f1r2-tar-gz ${prefix}.${shard}.f1r2.tar.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
