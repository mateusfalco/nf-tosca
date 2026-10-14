// modules/local/bcftools/annotate/main.nf

process BCFTOOLS_ANNOTATE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24" 
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(snb_vcf), path(snb_tbi)

    output:
    tuple val(meta), path("*.annotated.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.annotated.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    # ====================================================================
    # SOFT tagging against the Systematic-Noise Baseline (SNB) -- derived
    # from Illumina DRAGEN's Somatic Systematic Noise Baseline Collection
    # v2.0.0 (see docs/systematic-noise-baseline.md for provenance and the
    # difference from how DRAGEN itself applies these files).
    #
    # The SNB VCF (nextflow.config wes_snb_url / ffpe_wgs_snb_url) is an
    # allele-level artifact list: CHROM/POS/REF/ALT of recurrent
    # sequencing/alignment noise, with INFO MEAN/MAX (VAF of the noise) and
    # NS (how many panel normals were noisy there). Indel rows carry
    # ALT=<DEL>/<INS> and therefore never allele-match -- SNVs only.
    #
    # This step is SOFT: the FILTER column is NOT touched (a PASS somatic
    # call on a noise site stays PASS), so the SEQC2-validated PASS set is
    # unchanged. It only ADDS, to records that allele-match the SNB:
    #   INFO/SNB       flag
    #   INFO/SNB_MEAN  the panel mean noise VAF
    #   INFO/SNB_MAX   the panel max noise VAF
    #   INFO/SNB_NS    the panel noisy-sample count
    # Filter on these downstream (e.g. drop SNB_MAX > 0.3 in maftools/R) --
    # they are retained into the MAF via VCF2MAF --retain-info (conf/modules.config).
    # ====================================================================
    cat > snb_hdr.txt <<'EOF'
##INFO=<ID=SNB,Number=0,Type=Flag,Description="Allele matches the Illumina DRAGEN systematic-noise baseline (see docs/systematic-noise-baseline.md)">
##INFO=<ID=SNB_MEAN,Number=1,Type=Float,Description="SNB panel: mean VAF of the systematic noise at this allele">
##INFO=<ID=SNB_MAX,Number=1,Type=Float,Description="SNB panel: max VAF of the systematic noise at this allele">
##INFO=<ID=SNB_NS,Number=1,Type=Integer,Description="SNB panel: number of noisy samples supporting this allele">
EOF

    # bcftools annotate with a VCF -a file and ALT in -c does NOT allele-match
    # in bcftools 1.12-1.24: it matches by position and overwrites the call
    # ALT with the -a record ALT (a C>T call at a C-to-DEL SNB site became
    # C>DEL). The SNB is ~50% multiallelic, so that corrupted many records.
    # A TAB-delimited -a file matches CHROM/POS/REF/ALT as plain keys and
    # never rewrites the VCF columns -- the supported way to do allele-exact
    # INFO transfer. Build it from the SNB, split to biallelic (norm -m -any,
    # pure split, no reference) so each noise allele is its own key;
    # MEAN/MAX/NS are site-level in the source and copied to each.
    bcftools norm -m -any ${snb_vcf} 2> norm.log \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/MEAN\\t%INFO/MAX\\t%INFO/NS\\n' \\
        | bgzip > snb.tab.gz
    tabix -s1 -b2 -e2 snb.tab.gz

    bcftools annotate \\
        -a snb.tab.gz \\
        -h snb_hdr.txt \\
        -c CHROM,POS,REF,ALT,SNB_MEAN,SNB_MAX,SNB_NS \\
        -m +SNB \\
        ${args} \\
        -O z \\
        -o ${prefix}.annotated.vcf.gz \\
        ${vcf}

    # Index the newly annotated VCF
    tabix -p vcf ${prefix}.annotated.vcf.gz
    rm -f snb.tab.gz snb.tab.gz.tbi

    N_TAGGED=\$(bcftools view -H -i 'INFO/SNB=1' ${prefix}.annotated.vcf.gz | wc -l)
    echo ">>> SNB soft-tag: \${N_TAGGED} record(s) matched the systematic-noise baseline" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """
}
