// modules/local/custom/prepare_clinvar_benign/main.nf
//
// Builds a Benign / Likely_benign ClinVar position table for
// --clinvar_benign_mask (opt-in, not yet SEQC2-validated). Mirrors
// PREPARE_HOTSPOTS exactly (same source, same rename/split/dedup shape)
// but with the CLNSIG filter inverted: pathogenic-side there, benign-side
// here. Idea taken from Del Corvo et al. 2022 (Bioinformatics Advances,
// "TOSCA: an automated Tumor Only Somatic CAlling workflow"), whose
// tumor-only decision tree's third phase labels a variant germline if it
// is Benign/Likely_benign in ClinVar -- reusing the SAME ClinVar fetch
// TOSCA already has for --hotspot_rescue, pointed at the opposite CLNSIG
// values. See docs/next-accuracy-frontiers-2026-09.md.
//
// Output is a tab-indexed CHROM/POS/REF/ALT/SIG file (bcftools annotate
// -a), same shape as hotspots.tab.gz. storeDir-cached, separately from the
// pathogenic-side table (two ClinVar streams cold, cheap once cached).

process PREPARE_CLINVAR_BENIGN {
    label 'process_low'
    storeDir "${params.ref_cache_dir}/hotspots"

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    val clinvar_url

    output:
    tuple path("clinvar_benign.tab.gz"), path("clinvar_benign.tab.gz.tbi"), emit: tab
    path "versions.yml"                                                  , emit: versions

    script:
    """
    set -euo pipefail

    for i in \$(seq 1 22) X Y; do echo -e "\$i\tchr\$i"; done  > rename.txt
    echo -e "MT\tchrM" >> rename.txt
    bcftools view -i 'INFO/CLNSIG ~ "^Benign" || INFO/CLNSIG ~ "^Likely_benign" || INFO/CLNSIG ~ "Benign/Likely_benign"' "${clinvar_url}" -Ou \\
      | bcftools norm -m -any -Ou \\
      | bcftools view -e 'ALT="." || ALT="N" || ALT=""' -Ou \\
      | bcftools annotate --rename-chrs rename.txt -Ov \\
      | awk -F'\\t' 'BEGIN{OFS="\\t"} !/^#/ {
            sig="."; n=split(\$8,a,";"); for(i=1;i<=n;i++){ if(a[i]~/^CLNSIG=/ && sig=="."){ sub(/^CLNSIG=/,"",a[i]); sig=a[i] } }
            print \$1,\$2,\$4,\$5,sig }' \\
      | sort -k1,1 -k2,2n -k3,3 -k4,4 -u | bgzip > clinvar_benign.tab.gz
    rm -f rename.txt

    tabix -s1 -b2 -e2 clinvar_benign.tab.gz
    N=\$(zcat clinvar_benign.tab.gz | wc -l)
    echo ">>> ClinVar benign/likely-benign: \$N position(s)" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        clinvar_source: "${clinvar_url}"
        benign_positions: \$N
    END_VERSIONS
    """
}
