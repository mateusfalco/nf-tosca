// modules/local/custom/prepare_contam_resource/main.nf
//
// Opt-in (--hires_contam): derive a HIGH-RESOLUTION common-biallelic-SNP
// resource for GATK GetPileupSummaries / CalculateContamination from the
// gnomAD germline resource TOSCA already downloads (af-only-gnomad.hg38).
//
// The default resource, small_exac_common_3.hg38 (GATK best-practices, GDC
// parity), has only ~59k sites genome-wide -- fine for a whole exome, thin
// for a targeted panel (a 2 Mb panel intersects only a few hundred), which
// makes the tumor-only contamination point estimate noisy. gnomAD filtered
// to biallelic SNPs with 5% <= AF <= 95% gives ~7M sites (~140x denser),
// so even a small panel retains enough hom-alt sites for a stable estimate.
// GetPileupSummaries only ever walks the sites inside -L (the capture BED
// intersection), so the extra density costs pileup time proportional to
// the captured region, not the whole 7M.
//
// storeDir-cached: computed at most once per ref_cache, independent of the
// sample BED (the BED intersection happens later, in GetPileupSummaries).

process PREPARE_CONTAM_RESOURCE {
    tag "hires_contam"
    label 'process_medium'

    conda "bioconda::bcftools=1.19"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.19--h8b25389_0' :
        'quay.io/biocontainers/bcftools:1.19--h8b25389_0' }"

    storeDir "${params.ref_cache_dir}/contam_resource"

    input:
    tuple path(gnomad_vcf), path(gnomad_tbi)

    output:
    tuple path("gnomad_common_snps.contam.vcf.gz"), path("gnomad_common_snps.contam.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def af_min = params.hires_contam_af_min ?: 0.05
    def af_max = params.hires_contam_af_max ?: 0.95
    """
    set -euo pipefail

    # Biallelic SNPs only, common in the population (AF within the window).
    # GetPileupSummaries requires INFO/AF -- af-only-gnomad carries it.
    bcftools view \\
        --threads ${task.cpus} \\
        -m2 -M2 -v snps \\
        -i 'INFO/AF>=${af_min} && INFO/AF<=${af_max}' \\
        -Oz -o gnomad_common_snps.contam.vcf.gz \\
        ${gnomad_vcf}
    bcftools index -t --threads ${task.cpus} gnomad_common_snps.contam.vcf.gz

    N=\$(bcftools index -n gnomad_common_snps.contam.vcf.gz)
    echo ">>> hi-res contamination resource: \${N} common biallelic SNPs (AF ${af_min}-${af_max})" >&2
    [ "\$N" -ge 100000 ] || { echo "FATAL: only \${N} sites -- gnomAD filter looks wrong" >&2; exit 1; }

    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" \\
      "\$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //')" > versions.yml
    """
}
