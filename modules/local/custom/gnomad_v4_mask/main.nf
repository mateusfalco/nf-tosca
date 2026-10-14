// modules/local/custom/gnomad_v4_mask/main.nf

process GNOMAD_V4_MASK {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(gnomad_v4_vcf), path(gnomad_v4_tbi)

    output:
    tuple val(meta), path("*.gnomad4.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.gnomad4.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    # ====================================================================
    # SUPPLEMENTARY external annotation against gnomAD v4.1 -- see
    # docs/next-accuracy-frontiers-2026-09.md §2b. Unlike --gnomad_v4_local
    # (which replaces Mutect2's OWN --germline-resource and was found
    # CLOSED NEGATIVE), this never touches Mutect2's calling or its own
    # POPAF: the 2017 resource keeps driving the actual variant calling and
    # filtering. This step only ADDS an INFO/GNOMAD4_AF annotation on top
    # of the already-filtered calls, so it can only catch additional false
    # positives the 2017-resource-based POPAF missed -- it cannot lose
    # information or regress recall the way the internal swap did.
    #
    # -R against the (indexed) query VCF restricts the genome-wide gnomAD
    # v4 resource to just the positions actually called here before the
    # norm/query pass -- avoids scanning tens of millions of irrelevant
    # sites per sample.
    #
    # Same allele-exact TAB-join pattern as BCFTOOLS_ANNOTATE's SNB step
    # (see modules/local/bcftools/annotate/main.nf for why: bcftools
    # annotate's -a VCF + -c ALT does NOT allele-match, it rewrites the
    # query's ALT with the resource's ALT at that position).
    # ====================================================================
    cat > hdr.txt <<'EOF'
##INFO=<ID=GNOMAD4_AF,Number=1,Type=Float,Description="Allele frequency in gnomAD v4.1 exomes (AC0-excluded, AS_VQSR-kept build; supplementary external annotation independent of Mutect2's own --germline-resource -- see docs/next-accuracy-frontiers-2026-09.md sec2b)">
EOF

    bcftools view -R ${vcf} ${gnomad_v4_vcf} 2> view.log \\
        | bcftools norm -m -any 2> norm.log \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\n' \\
        | bgzip > gnomad4.tab.gz
    tabix -s1 -b2 -e2 gnomad4.tab.gz

    bcftools annotate \\
        -a gnomad4.tab.gz \\
        -h hdr.txt \\
        -c CHROM,POS,REF,ALT,GNOMAD4_AF \\
        -O z \\
        -o ${prefix}.gnomad4.vcf.gz \\
        ${vcf}
    tabix -p vcf ${prefix}.gnomad4.vcf.gz
    rm -f gnomad4.tab.gz gnomad4.tab.gz.tbi

    N_TAGGED=\$(bcftools view -H -i 'INFO/GNOMAD4_AF!="."' ${prefix}.gnomad4.vcf.gz | wc -l)
    echo ">>> gnomAD v4 mask: \${N_TAGGED} record(s) matched gnomAD v4.1 exomes" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """
}
