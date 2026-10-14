 process FETCH_OSF_FILE {
     tag "download_osf"
     label 'process_low'

     // One-time download: cached outside work/ so it survives work/ cleanup.
     // Clear params.ref_cache_dir manually to force a re-download. Safe to
     // share one storeDir across the Alu/WES-SNB/FFPE-SNB call sites since
     // each produces distinctly-named output files.
     storeDir "${params.ref_cache_dir}/osf"

     conda "conda-forge::aria2=1.37.0"
     container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
         'docker://ghcr.io/mateusfalco/tosca-ref-tools:1' :
         'ghcr.io/mateusfalco/tosca-ref-tools:1' }"
 
     input:
     val url1
     val url2
     val name1
     val name2
 
     output:
     path "${name1}"                                        , emit: file1
     tuple path("*.vcf.gz"), path("*.vcf.gz.tbi"), optional: true , emit: vcf_tbi
     path "versions.yml"                                    , emit: versions
 
     script:
     """
     # Download Primário (Reduzido para 2 conexões para não acionar firewall do Google Cloud)
     aria2c -c -x 2 -s 2 --min-split-size=20M --file-allocation=none "${url1}" -o "${name1}"
     
     # Download Secundário (Opcional, para arquivos de índice .tbi)
     if [ "${url2}" != "null" ]; then
         aria2c -c -x 2 -s 2 --min-split-size=20M --file-allocation=none "${url2}" -o "${name2}"
     fi
 
     cat <<-END_VERSIONS > versions.yml
     "${task.process}":
         aria2: \$(aria2c --version | head -n 1 | awk '{print \$3}')
     END_VERSIONS
     """
 }
