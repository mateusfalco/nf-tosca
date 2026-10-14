process PREPARE_VEP_CACHE {
    tag "Extract_VEP"
    label 'process_high'

    // One-time download: cached outside work/ so the 14GB archive survives
    // work/ cleanup. Clear params.ref_cache_dir manually to force a refresh.
    // The subdir carries the cache version -- the 104 and 116 archives both
    // extract to homo_sapiens/<release>_GRCh38/, so a shared 'vep_cache' dir
    // would let a prior gdc (104) run satisfy a later latest (116) run and
    // VEP would fail "No cache found for version 116".
    storeDir "${params.ref_cache_dir}/vep_cache_${params.annotation_mode == 'latest' ? params.vep_latest_cache_version : params.vep_gdc_cache_version}"

    conda "conda-forge::wget=1.25.0 conda-forge::tar=1.35"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mateusfalco/tosca-ref-tools:1' :
        'ghcr.io/mateusfalco/tosca-ref-tools:1' }"

    input:
    val archive_url

    output:
    path "vep_cache"    , emit: cache
    path "versions.yml" , emit: versions

    script:
    """
    echo "Downloading VEP Cache with resilient single-threaded connection..."
        
    wget -c -t 20 --waitretry=10 --read-timeout=120 -O vep_archive.tar.gz "${archive_url}"
    
    echo "Download completed. Extracting 14GB archive (this may take a while)..."
    mkdir -p vep_cache
    tar -xzf vep_archive.tar.gz -C vep_cache/
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        wget: \$(wget --version | head -n 1 | awk '{print \$3}')
        tar: \$(tar --version | head -n 1 | awk '{print \$4}')
    END_VERSIONS
    """
}
