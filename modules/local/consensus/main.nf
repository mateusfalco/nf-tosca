// modules/local/consensus/main.nf
//
// Two-caller consensus tag. Marks every Mutect2 record that a second,
// independent caller (LoFreq) also called at the same allele with
// INFO/CONFIRMED. Non-destructive -- FILTER is untouched. The actual
// "keep only confirmed PASS" step is BCTOOLS_POSTFILTER (params.consensus_filter),
// mirroring the SNB / common-variant pattern.
//
// Allele-exact match via a tab-delimited -a file (a VCF -a file with ALT in
// -c overwrites the call's ALT in bcftools 1.12-1.24 -- see the SNB module).

process CONSENSUS_TAG {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)          // Mutect2 filtered
    tuple val(meta2), path(caller2_vcf), path(caller2_tbi)   // LoFreq

    output:
    tuple val(meta), path("*.consensus.vcf.gz"), path("*.consensus.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat > cons_hdr.txt <<'EOF'
##INFO=<ID=CONFIRMED,Number=0,Type=Flag,Description="Allele also called by the second caller (LoFreq); part of the two-caller consensus">
##INFO=<ID=CONFIRMED_FILTER,Number=1,Type=String,Description="The second caller's FILTER value at this allele">
EOF

    # allele-exact key table from the 2nd caller: CHROM POS REF ALT FILTER
    bcftools norm -m -any ${caller2_vcf} 2>/dev/null \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\n' \\
        | bgzip > c2.tab.gz
    tabix -s1 -b2 -e2 c2.tab.gz

    bcftools annotate \\
        -a c2.tab.gz \\
        -h cons_hdr.txt \\
        -c CHROM,POS,REF,ALT,CONFIRMED_FILTER \\
        -m +CONFIRMED \\
        -O z -o ${prefix}.consensus.vcf.gz \\
        ${vcf}
    tabix -p vcf ${prefix}.consensus.vcf.gz
    rm -f c2.tab.gz c2.tab.gz.tbi

    NP=\$(bcftools view -H -f PASS ${prefix}.consensus.vcf.gz | wc -l)
    NC=\$(bcftools view -H -f PASS -i 'INFO/CONFIRMED=1' ${prefix}.consensus.vcf.gz | wc -l)
    echo ">>> consensus: \$NC of \$NP Mutect2 PASS calls confirmed by LoFreq" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """
}
