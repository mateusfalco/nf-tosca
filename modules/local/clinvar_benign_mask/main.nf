// modules/local/clinvar_benign_mask/main.nf
//
// --clinvar_benign_mask (opt-in; validated as a real but marginal gain on
// both tissues). Tags every Mutect2 record whose CHROM/POS/REF/ALT is a
// curated ClinVar Benign/Likely_benign position with INFO/CLINVAR_BENIGN (+
// CLINVAR_BENIGN_SIG). BCFTOOLS_POSTFILTER then drops PASS calls carrying
// this flag (same style as the POPAF common-variant mask) -- unless the
// record is also a HOTSPOT, which always wins (see hs_guard in
// modules/local/bcftools/postfilter/).
//
// Idea + design taken from Del Corvo et al. 2022 (Bioinformatics Advances,
// "TOSCA: an automated Tumor Only Somatic CAlling workflow"), whose
// tumor-only decision tree's third phase labels a variant germline if it
// is Benign/Likely_benign in ClinVar. A population-AF-based filter
// (POPAF<threshold) can never catch a variant ClinVar has independently
// curated as benign but that happens to be rare/private in gnomAD -- this
// is an orthogonal, curation-based signal, not a frequency one.
//
// Allele-exact match via a tab-delimited -a file (see HOTSPOT_RESCUE /
// BCFTOOLS_ANNOTATE for why: a VCF -a file with ALT in -c rewrites the
// call's own ALT column in bcftools 1.12-1.24, corrupting multiallelic
// sites -- the TAB-file form is the safe, allele-exact way).

process CLINVAR_BENIGN_MASK {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(benign_tab), path(benign_tbi)

    output:
    tuple val(meta), path("*.clinvarbenign.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.clinvarbenign.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\n' \\
      '##INFO=<ID=CLINVAR_BENIGN,Number=0,Type=Flag,Description="Position matches a ClinVar Benign/Likely_benign variant (--clinvar_benign_mask)">' \\
      '##INFO=<ID=CLINVAR_BENIGN_SIG,Number=1,Type=String,Description="ClinVar significance string at this allele">' \\
      > cb_hdr.txt

    bcftools annotate \\
        -a ${benign_tab} \\
        -h cb_hdr.txt \\
        -c CHROM,POS,REF,ALT,CLINVAR_BENIGN_SIG \\
        -m +CLINVAR_BENIGN \\
        -O z -o ${prefix}.clinvarbenign.vcf.gz \\
        ${vcf}
    tabix -p vcf ${prefix}.clinvarbenign.vcf.gz

    NB=\$(bcftools view -H -i 'INFO/CLINVAR_BENIGN=1' ${prefix}.clinvarbenign.vcf.gz | wc -l)
    echo ">>> ClinVar benign mask: \$NB candidate(s) matched" >&2

    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" \\
      "\$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')" > versions.yml
    """
}
