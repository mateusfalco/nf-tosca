 process FETCH_OSF_FILE {
     tag "download_osf"
     label 'process_low'

     // One-time download: cached outside work/ so it survives work/ cleanup.
     // Clear params.ref_cache_dir manually to force a re-download. Safe to
     // share one storeDir across the Alu/WES-SNB/FFPE-SNB call sites since
     // each produces distinctly-named output files -- AS LONG AS every
     // output is matched by exact name, never by glob (see `vcf_tbi` below).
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
     // Exact names, NOT a glob: storeDir is a single shared directory
     // across every FETCH_OSF_FILE call site (Alu/WES-SNB/FFPE-SNB), so
     // once more than one of those has ever run on a box, it holds several
     // *.vcf.gz/*.tbi pairs at once. A `path("*.vcf.gz")` glob here matched
     // ALL of them regardless of which one THIS invocation asked for --
     // confirmed 2026-10-16: with both the WES and FFPE baselines present
     // (coexisting since 2026-09-07/09-11), every SNB-tagging run silently
     // fed BOTH into `bcftools norm`, unioning the two baselines instead of
     // using the single one `--assay_condition` requested (33 real matches
     // for WES alone vs. 76 once FFPE's un-requested extra entries leaked
     // in). Exact names make each call site only ever pick up its own file.
     tuple path("${name1}"), path("${name2}"), optional: true , emit: vcf_tbi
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
