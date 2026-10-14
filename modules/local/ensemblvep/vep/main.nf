process ENSEMBL_VEP {
    tag "$meta.id"
    label 'process_high'

    // VEP binary is 116.2 in BOTH annotation modes. ensembl-vep 104.3 pins
    // perl 5.26, which the current bioconda dependency graph can no longer
    // satisfy (perl-text-csv was rebuilt for perl >=5.32) -- the 104.3 env
    // is simply not installable any more. 116.2 reads the release-104 cache
    // fine with --cache_version 104. Only the *cache* (gene model + pop DBs)
    // changes between modes. See docs/vep-version.md.
    conda "bioconda::ensembl-vep=116.2"
    container "quay.io/biocontainers/ensembl-vep:116.2--pl5321h2a3209d_0"

    input:
    tuple val(meta), path(vcf), path(vcf_idx)
    tuple val(meta2), path(fasta)
    path vep_cache_dir

    output:
    tuple val(meta), path("*.vep.vcf.gz"), emit: vcf
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def latest = params.annotation_mode == 'latest'
    def cache_version = latest ? params.vep_latest_cache_version : params.vep_gdc_cache_version
    def mode_args     = latest ? (params.vep_latest_extra_args ?: '') : ''
    // (VEP annotates exactly what is in the input VCF -- for WES that VCF is
    // already capture-BED-restricted by the scattered Mutect2 step, so no
    // region argument is needed here.)
    """
    # Isolate Perl. VEP is Perl and must use THIS env's perl + deps (DBI,
    # Bio::EnsEMBL, ...). Under -profile conda / bare, the host leaks in two
    # ways (docker is immune -- fresh env):
    #   1. another anaconda env earlier in PATH -> `#!/usr/bin/env perl` in
    #      bin/vep picks the WRONG perl, whose @INC has no DBI.pm;
    #   2. a host PERL5LIB / PERLLIB -> prepended to @INC, VEP loads an
    #      incompatible module tree and aborts (base.pm compilation failure).
    # Resolve `vep` and its env BEFORE touching PATH, then run it with that
    # env's own perl explicitly (bypasses the #!/usr/bin/env perl lookup),
    # with that env's bin ahead of PATH (for vep's child tabix/bgzip) and no
    # inherited Perl lib vars.
    unset PERL5LIB PERLLIB PERL_LOCAL_LIB_ROOT PERL_MB_OPT PERL_MM_OPT PERL5OPT 2>/dev/null || true
    # Derive the env from where `vep` actually resolves (that IS the env we
    # must run) -- do NOT trust CONDA_PREFIX first: on some hosts Nextflow's
    # activation leaves it pointing at the base/login env, not the task env.
    _vep="\$(command -v vep 2>/dev/null || true)"
    if [ -n "\$_vep" ]; then _env="\$(cd -- "\$(dirname -- "\$_vep")/.." && pwd)"; else _env="\${CONDA_PREFIX:-}"; fi
    if [ -n "\$_env" ] && [ -x "\$_env/bin/perl" ] && [ -e "\$_env/bin/vep" ]; then
        export PATH="\$_env/bin:\$PATH"
        VEP="\$_env/bin/perl \$_env/bin/vep"
    else
        VEP="vep"
    fi
    echo ">>> VEP runner: \$VEP" >&2

    \$VEP \\
        --input_file ${vcf} \\
        --output_file ${prefix}.raw.vep.vcf.gz \\
        --format vcf \\
        --vcf \\
        --compress_output bgzip \\
        --fasta ${fasta} \\
        --dir_cache ${vep_cache_dir} \\
        --cache \\
        --cache_version ${cache_version} \\
        --offline \\
        --assembly GRCh38 \\
        --species homo_sapiens \\
        --symbol \\
        --biotype \\
        --canonical \\
        --fork ${task.cpus} \\
        --no_stats \\
        --force_overwrite \\
        ${mode_args} \\
        $args

    # Normalise the CSQ consequence vocabulary back to what VEP 104.3 emitted:
    # VEP 105+ appends three finer splice sub-terms
    # (splice_polypyrimidine_tract_variant / splice_donor_region_variant /
    # splice_donor_5th_base_variant) to a retained primary term. vcf2maf
    # 1.6.21 has no MAF class for them ("Unrecognized effect ... lowest
    # priority") and 1.6.22 maps them to a nonsense `Targeted_Region`.
    # Stripping them leaves the primary term (splice_region_variant /
    # intron_variant) so the MAF Variant_Classification is byte-stable.
    # See docs/vep-version.md for the measured impact.
    zcat ${prefix}.raw.vep.vcf.gz \\
      | sed -E 's/(splice_polypyrimidine_tract_variant|splice_donor_region_variant|splice_donor_5th_base_variant)&//g; s/&(splice_polypyrimidine_tract_variant|splice_donor_region_variant|splice_donor_5th_base_variant)//g' \\
      | bgzip -c > ${prefix}.vep.vcf.gz
    rm -f ${prefix}.raw.vep.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ensemblvep: \$( \$VEP --help 2>&1 | sed -n 's/.*ensembl-vep *: *\\([0-9.]*\\).*/\\1/p' | head -1 )
        cache_version: ${cache_version}
        annotation_mode: ${params.annotation_mode}
    END_VERSIONS
    """
}
