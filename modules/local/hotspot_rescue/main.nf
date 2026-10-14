// modules/local/hotspot_rescue/main.nf
//
// Clinical safety net (--hotspot_rescue / --clinical). Tags every Mutect2
// record -- PASS or not -- whose CHROM/POS/REF/ALT is a curated hotspot /
// known-pathogenic position with INFO/HOTSPOT (+ HOTSPOT_SIG, the
// significance string). BCFTOOLS_POSTFILTER then makes HOTSPOT records
// immune to its drops, and TOSCA_TIER puts them top, so a borderline
// BRAF V600E / KRAS G12C is never lost.
//
// Non-destructive: FILTER is untouched (the "rescue" is that the record
// survives POSTFILTER and is tiered `hotspot`). Allele-exact match via a
// tab-delimited -a file (a VCF -a file with ALT in -c overwrites the call
// ALT in bcftools 1.12-1.24 -- see the SNB module).

process HOTSPOT_RESCUE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(hs_tab), path(hs_tbi)

    output:
    tuple val(meta), path("*.hotspot.vcf.gz"), path("*.hotspot.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\n' \\
      '##INFO=<ID=HOTSPOT,Number=0,Type=Flag,Description="Position matches a curated cancer hotspot / known-pathogenic variant (ClinVar P/LP + Oncogenic, or --hotspot_vcf)">' \\
      '##INFO=<ID=HOTSPOT_SIG,Number=1,Type=String,Description="ClinVar/hotspot significance at this allele">' \\
      > hs_hdr.txt

    bcftools annotate \\
        -a ${hs_tab} \\
        -h hs_hdr.txt \\
        -c CHROM,POS,REF,ALT,HOTSPOT_SIG \\
        -m +HOTSPOT \\
        -O z -o ${prefix}.hotspot.vcf.gz \\
        ${vcf}
    tabix -p vcf ${prefix}.hotspot.vcf.gz

    NH=\$(bcftools view -H -i 'INFO/HOTSPOT=1' ${prefix}.hotspot.vcf.gz | wc -l)
    NR=\$(bcftools view -H -i 'INFO/HOTSPOT=1 && FILTER!="PASS"' ${prefix}.hotspot.vcf.gz | wc -l)
    echo ">>> hotspot rescue: \$NH candidate(s) at hotspot positions (\$NR non-PASS -> rescued)" >&2

    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" \\
      "\$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')" > versions.yml
    """
}
