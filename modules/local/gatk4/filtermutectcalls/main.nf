// modules/local/gatk4/filtermutectcalls/main.nf

process GATK_FILTERMUTECTCALLS {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    // Agrupamos todos os artefatos probabilísticos na tupla da amostra.
    // Usaremos listas vazias '[]' no subworkflow caso algum deles não seja gerado.
    tuple val(meta), path(vcf), path(vcf_idx), path(stats), path(contamination), path(segmentation), path(ob_priors)
    
    // Referências como Value Channels limpos
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.filtered.vcf.gz"), path("*.filtered.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    // Comandos condicionais: só adiciona a flag se o arquivo existir e não for uma lista vazia
    def contamination_cmd = contamination && contamination.name != '[]' ? "--contamination-table ${contamination}" : ""
    def segmentation_cmd  = segmentation  && segmentation.name  != '[]' ? "--tumor-segmentation ${segmentation}" : ""
    def ob_priors_cmd     = ob_priors     && ob_priors.name     != '[]' ? "--ob-priors ${ob_priors}" : ""

    """
    gatk --java-options "-Xmx${avail_mem}M" FilterMutectCalls \\
        -R ${fasta} \\
        -V ${vcf} \\
        --stats ${stats} \\
        ${contamination_cmd} \\
        ${segmentation_cmd} \\
        ${ob_priors_cmd} \\
        ${args} \\
        -O ${prefix}.filtered.vcf.gz \\
        --create-output-variant-index true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
