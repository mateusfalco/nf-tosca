// modules/local/custom/prepare_hotspots/main.nf
//
// Builds the hotspot / known-pathogenic position table used by
// HOTSPOT_RESCUE (--hotspot_rescue / --clinical). Default source is ClinVar
// GRCh38, filtered to Pathogenic / Likely_pathogenic (germline
// classification) OR Oncogenic / Likely_oncogenic (somatic classification),
// SNV + indel, chr-renamed to GRCh38.d1.vd1 naming. Output is a tab-indexed
// CHROM/POS/REF/ALT/SIG file (bcftools annotate -a). storeDir-cached.
//
// Skipped when the user supplies --hotspot_vcf (that path is used directly,
// see workflows/tosca.nf).
//
// storeDir caches purely on OUTPUT filename, not input content -- same trap
// found and fixed in SANITIZE_LOCAL_GNOMAD_V4/SANITIZE_LOCAL_PON (see those
// modules' comments). A fixed "hotspots.tab.gz" name would silently reuse a
// stale table across any of: switching --hotspot_vcf on/off, pointing it at
// a *different* file, or (default branch) a future --clinvar_url change.
// ${prefix} is derived from whichever input actually varies the output
// (user_src when a user file is given, else clinvar_url), not from
// user_vcf.name -- basename alone collides across directories.

process PREPARE_HOTSPOTS {
    label 'process_low'
    storeDir "${params.ref_cache_dir}/hotspots"

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    val  clinvar_url
    path user_vcf     // a user-supplied hotspot VCF, or NO_FILE
    val  user_src     // user_vcf's source path string, or 'NO_FILE'

    output:
    tuple path("${prefix}.hotspots.tab.gz"), path("${prefix}.hotspots.tab.gz.tbi"), emit: tab
    path "versions.yml"                                                          , emit: versions

    script:
    def have_user = user_vcf && user_vcf.name != 'NO_FILE' && user_vcf.name != '[]'
    prefix = (have_user ? user_src : clinvar_url).toString().replaceAll(/[^A-Za-z0-9_.-]/, '_')
    """
    set -euo pipefail

    if [ '${have_user}' = 'true' ]; then
        # user-supplied VCF: assume GRCh38.d1.vd1 chr naming already; just
        # split multiallelics and pull CHROM/POS/REF/ALT (+ CLNSIG/ONC if any).
        ( bcftools norm -m -any '${user_vcf}' 2>/dev/null \\
          | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/CLNSIG\\t%INFO/ONC\\n' 2>/dev/null \\
          || bcftools norm -m -any '${user_vcf}' 2>/dev/null \\
             | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' 2>/dev/null | awk -F'\\t' 'BEGIN{OFS="\\t"}{print \$0,".","."}' ) \\
          | awk -F'\\t' 'BEGIN{OFS="\\t"} { sig=(\$5!="." && \$5!="") ? \$5 : \$6; if(sig=="")sig="hotspot"; print \$1,\$2,\$3,\$4,sig }' \\
          | sort -k1,1 -k2,2n -k3,3 -k4,4 -u | bgzip > ${prefix}.hotspots.tab.gz
    else
        # bcftools 1.24's htslib is built with libcurl -- stream ClinVar
        # straight from the URL (one sequential pass, no index needed).
        for i in \$(seq 1 22) X Y; do echo -e "\$i\tchr\$i"; done  > rename.txt
        echo -e "MT\tchrM" >> rename.txt
        bcftools view -i 'INFO/CLNSIG ~ "Pathogenic" || INFO/CLNSIG ~ "Likely_pathogenic" || INFO/ONC ~ "Oncogenic" || INFO/ONC ~ "Likely_oncogenic"' "${clinvar_url}" -Ou \\
          | bcftools norm -m -any -Ou \\
          | bcftools view -e 'ALT="." || ALT="N" || ALT=""' -Ou \\
          | bcftools annotate --rename-chrs rename.txt -Ov \\
          | awk -F'\\t' 'BEGIN{OFS="\\t"} !/^#/ {
                sig="."; n=split(\$8,a,";"); for(i=1;i<=n;i++){ if(a[i]~/^CLNSIG=/ && sig=="."){ sub(/^CLNSIG=/,"",a[i]); sig=a[i] } }
                if(sig=="."){ for(i=1;i<=n;i++){ if(a[i]~/^ONC=/){ sub(/^ONC=/,"",a[i]); sig=a[i] } } }
                print \$1,\$2,\$4,\$5,sig }' \\
          | sort -k1,1 -k2,2n -k3,3 -k4,4 -u | bgzip > ${prefix}.hotspots.tab.gz
        rm -f rename.txt
    fi

    tabix -s1 -b2 -e2 ${prefix}.hotspots.tab.gz
    N=\$(zcat ${prefix}.hotspots.tab.gz | wc -l)
    echo ">>> hotspots: \$N position(s) (\$([ '${have_user}' = 'true' ] && echo '--hotspot_vcf' || echo 'ClinVar P/LP + Oncogenic'))" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        clinvar_source: "${clinvar_url}"
        hotspot_positions: \$N
    END_VERSIONS
    """
}
