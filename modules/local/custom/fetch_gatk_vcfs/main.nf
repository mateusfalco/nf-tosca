process FETCH_GATK_VCFS {
    tag "Fetch_GATK_VCFs"
    // Bumped from process_low: 7 aria2c downloads now run concurrently
    // instead of sequentially, so a bit more headroom for their overhead.
    label 'process_medium'

    // One-time download: cached outside work/ so it survives work/ cleanup.
    // Clear params.ref_cache_dir manually to force a re-download.
    storeDir "${params.ref_cache_dir}/raw_vcfs"

    // Usa a imagem com as ferramentas de rede
    conda "conda-forge::aria2=1.37.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mateusfalco/tosca-ref-tools:1' :
        'ghcr.io/mateusfalco/tosca-ref-tools:1' }"

    input:
    val dbsnp_url
    val pon_url
    val pon_tbi_url
    val gnomad_url
    val gnomad_tbi_url
    val contam_url
    val contam_tbi_url
    val mills_url
    val mills_tbi_url

    output:
    path "dbsnp.vcf.gz"       , emit: dbsnp
    path "pon.vcf.gz"         , emit: pon
    path "pon.vcf.gz.tbi"     , emit: pon_tbi
    path "gnomad.vcf.gz"      , emit: gnomad
    path "gnomad.vcf.gz.tbi"  , emit: gnomad_tbi
    path "contam.vcf.gz"      , emit: contam
    path "contam.vcf.gz.tbi"  , emit: contam_tbi
    path "mills.vcf.gz"       , emit: mills
    path "mills.vcf.gz.tbi"   , emit: mills_tbi

    script:
    """
    set -euo pipefail
    echo "Staging GATK VCFs in parallel via aria2c..."

    pids=()
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${dbsnp_url}"      -o dbsnp.vcf.gz      & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${pon_url}"        -o pon.vcf.gz        & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${pon_tbi_url}"    -o pon.vcf.gz.tbi    & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${gnomad_url}"     -o gnomad.vcf.gz     & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${gnomad_tbi_url}" -o gnomad.vcf.gz.tbi & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${contam_url}"     -o contam.vcf.gz     & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${contam_tbi_url}" -o contam.vcf.gz.tbi & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${mills_url}"      -o mills.vcf.gz      & pids+=(\$!)
    aria2c -c -x 16 -s 16 --min-split-size=1M --file-allocation=none "${mills_tbi_url}"  -o mills.vcf.gz.tbi  & pids+=(\$!)

    # wait on each PID individually (not a bare `wait`) so a failed download
    # actually fails the task instead of being silently swallowed
    for pid in "\${pids[@]}"; do
        wait "\$pid"
    done
    """
}
