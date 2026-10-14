process MULTIQC {
    label 'process_single'
 
    conda "bioconda::multiqc=1.35"      
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://community.wave.seqera.io/library/multiqc:1.35--c5313f6c74976ae9' :
        'community.wave.seqera.io/library/multiqc:1.35--c5313f6c74976ae9' }"

    input:    
    path multiqc_files, stageAs: "?/*"

    output:
    path "*multiqc_report.html", emit: report,  optional: true
    path "*_data"              , emit: data,    optional: true
    path "versions.yml"        , emit: versions

    script:
    """
    multiqc .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$( multiqc --version | sed -e "s/multiqc, version //g" )
    END_VERSIONS
    """
}
