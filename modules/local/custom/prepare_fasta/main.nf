process PREPARE_GDC_FASTA {
    tag "Extract_FASTA"
    label 'process_low'

    // One-time download: cached outside work/ so it survives work/ cleanup.
    // Clear params.ref_cache_dir manually to force a re-download.
    storeDir "${params.ref_cache_dir}/fasta"

    conda "conda-forge::aria2=1.37.0 conda-forge::tar=1.35"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mateusfalco/tosca-ref-tools:1' :
        'ghcr.io/mateusfalco/tosca-ref-tools:1' }"

    input:
    val archive_url

    output:
    path "GRCh38.d1.vd1.fa" , emit: fasta
    path "versions.yml"     , emit: versions

    script:
    """
    # High-performance parallel staging
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none \\
           --max-tries=5 --retry-wait=5 --timeout=120 \\
           "${archive_url}" -o fasta_archive.tar.gz
           
    tar -xzf fasta_archive.tar.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        aria2: \$(aria2c --version | head -n 1 | awk '{print \$3}')
        tar: \$(tar --version | head -n 1 | awk '{print \$4}')
    END_VERSIONS
    """
}
