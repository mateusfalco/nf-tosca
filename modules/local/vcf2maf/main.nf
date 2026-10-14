process VCF2MAF {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::vcf2maf=1.6.21"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/vcf2maf:1.6.21--hdfd78af_0' :
        'quay.io/biocontainers/vcf2maf:1.6.21--hdfd78af_0' }"

    input:
    // REMOVIDO o path(vcf_idx) - Exigimos apenas o VCF!
    tuple val(meta), path(vcf)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai), path(dict)

    output:
    tuple val(meta), path("*.maf"), emit: maf
    path "versions.yml"           , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    # vcf2maf.pl is Perl; run it with THIS env's perl explicitly and its bin
    # ahead of PATH (for its samtools/tabix child calls), with host Perl lib
    # vars dropped -- same host-leak failure mode as ENSEMBL_VEP. -profile
    # docker is unaffected (fresh env).
    unset PERL5LIB PERLLIB PERL_LOCAL_LIB_ROOT PERL_MB_OPT PERL_MM_OPT PERL5OPT 2>/dev/null || true
    # Derive the env from where vcf2maf.pl resolves -- not CONDA_PREFIX (may
    # point at the base/login env, not the task env). See ENSEMBL_VEP.
    _v2m="\$(command -v vcf2maf.pl 2>/dev/null || true)"
    if [ -n "\$_v2m" ]; then _env="\$(cd -- "\$(dirname -- "\$_v2m")/.." && pwd)"; else _env="\${CONDA_PREFIX:-}"; fi
    if [ -n "\$_env" ] && [ -x "\$_env/bin/perl" ] && [ -e "\$_env/bin/vcf2maf.pl" ]; then
        export PATH="\$_env/bin:\$PATH"
        V2M="\$_env/bin/perl \$_env/bin/vcf2maf.pl"
    else
        V2M="vcf2maf.pl"
    fi
    echo ">>> vcf2maf runner: \$V2M" >&2

    # O vcf2maf precisa do VCF descompactado
    gunzip -c ${vcf} > uncompressed.vcf

    # Rodamos o vcf2maf apenas para formatar (pois a anotação já ocorreu no VEP)
    \$V2M \\
        --input-vcf uncompressed.vcf \\
        --output-maf ${prefix}.maf \\
        --tumor-id ${meta.id} \\
        --ref-fasta ${fasta} \\
        --ncbi-build GRCh38 \\
        --inhibit-vep \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vcf2maf: 1.6.21
    END_VERSIONS
    """
}
