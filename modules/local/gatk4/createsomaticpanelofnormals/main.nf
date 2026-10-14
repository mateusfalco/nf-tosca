// modules/local/gatk4/createsomaticpanelofnormals/main.nf
//
// Final step of GATK's standard Panel-of-Normals recipe: combines the
// GenomicsDB workspace built by GATK_GENOMICSDBIMPORT into one PoN VCF,
// optionally informed by a germline population-resource (gnomAD) per
// GATK's own recommendation. Part of the opt-in BUILD_PON subworkflow
// only; never used by the frozen tumor-calling path.

process GATK_CREATESOMATICPANELOFNORMALS {
    tag "pon"
    label 'process_medium'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    path genomicsdb
    path fasta
    path fai
    path dict
    path gnomad_vcf
    path gnomad_idx

    output:
    path "pon.vcf.gz"    , emit: vcf
    path "pon.vcf.gz.tbi", emit: tbi
    path "versions.yml"  , emit: versions

    script:
    def germline_cmd = gnomad_vcf && gnomad_vcf.name != '[]' ? "--germline-resource ${gnomad_vcf}" : ""
    def avail_mem     = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    gatk --java-options "-Xmx${avail_mem}M" CreateSomaticPanelOfNormals \\
        -R ${fasta} \\
        -V gendb://${genomicsdb} \\
        ${germline_cmd} \\
        -O pon.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
