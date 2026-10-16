// modules/local/bcftools/postfilter/main.nf
//
// Post-FilterMutectCalls masking + clinical tiering. Runs after
// GATK_FILTERMUTECTCALLS (+ optional SNB soft-tag, consensus tag, hotspot
// rescue), before VEP. Always adds INFO/TOSCA_TIER; never drops records.
//
// Until 2026-10-16 this masked by physically removing matching records
// (`bcftools view -e`), so they disappeared from this VCF and therefore
// from every MAF derived from it, including all.maf. A real cohort's
// downstream secondary analysis (germline/population use, not the
// somatic-calling validation this stack was built and SEQC2-tuned for)
// hit real information loss from that: rare germline variants present in
// gnomAD that the project's own germline scan never independently saw
// (so there was no other record of them at all), and common germline
// variants useful for allelic-imbalance analysis. See
// maf_campos_vazios.md for the diagnosis. Fixed by soft-masking instead
// (`bcftools filter -s TOSCA_MASK -m+`): every record survives, PASS
// records that match a mask term below get FILTER=TOSCA_MASK instead of
// PASS. Any consumer filtering on FILTER=PASS (including this project's
// own SEQC2 scoring, Table 2/3 in the manuscript, and
// tests/chr21_expected_signature.txt) sees an identical PASS set either
// way -- only all.maf / the "all" (non-PASS-restricted) view changes,
// from missing to present-but-masked.
//
// MASK terms (applied to PASS calls, never to INFO/HOTSPOT records):
//   default (unless --skip_common_variant_filter) -> INFO/POPAF < params.popaf_threshold.
//       Threshold is calling_mode-resolved in main.nf: 2 for strict_gdc
//       (gnomAD pop AF > 1%, Mutect2's own --germline-resource default ==
//       GDC's 'common_in_exac' mask), 6 for tosca_improved -- raised past
//       every real gnomAD-reported AF tier but strictly below the ~7.3
//       sentinel POPAF Mutect2 assigns to alleles absent from the resource
//       (confirmed empty gap in between; crossing the sentinel wipes ~98%
//       of true positives, all novel-to-gnomAD as expected of real somatic
//       calls -- see docs/gdc-reproducibility.md). SEQC2: threshold 2->6
//       alone is FF F1 +6.8pt / FFPE +7.6pt, ~10x the payoff of any other
//       single lever tried, with zero extra recall cost per FP removed.
//   --snb_filter vaf/all  -> SNB matches (docs/systematic-noise-baseline.md)
//   --consensus_filter    -> SNV PASS calls the 2nd caller did not confirm
//   --gnomad_v4_mask      -> INFO/GNOMAD4_AF > gnomad_v4_mask_af (external,
//       supplementary gnomAD v4.1 "joint" annotation added by GNOMAD_V4_MASK
//       -- Mutect2's OWN calling/POPAF is untouched, still
//       2017-resource-based; this only adds an extra masking signal.
//       tosca_improved DEFAULT since 2026-09-21 (SEQC2-validated positive on
//       both tissues, zero TP cost) when the joint resource exists locally
//       -- see docs/next-accuracy-frontiers-2026-09.md §2c)
//   --clinvar_benign_mask -> INFO/CLINVAR_BENIGN=1 (curation-based, not
//       frequency-based -- catches a ClinVar-curated benign variant even if
//       rare/private in gnomAD. Opt-in, not yet SEQC2-validated -- idea
//       from Del Corvo et al. 2022, see
//       docs/next-accuracy-frontiers-2026-09.md)
//   tlod_min (calling_mode-resolved, 7 for tosca_improved, default since
//       2026-10-04) -> INFO/TLOD < threshold (quality-based, not
//       frequency/curation-based -- a secondary cut tighter than
//       FilterMutectCalls' own TLOD handling). A full per-tissue curve
//       (5-12, plus 6.5/7.5) found TLOD>=7 is FF's individual optimum and
//       statistically ties FFPE's (0.7299 vs FFPE's own peak 0.7300 at
//       T=8) -- refines the single-point TLOD>=8 estimate in
//       docs/mutect2-rescue-filter-igv-review-2026-09.md. --skip_tlod_filter
//       opts out (strict_gdc never runs it); --tlod_min <N> overrides either
//       mode's default explicitly.
//
// TOSCA_TIER (mawk -- the bcftools biocontainer has mawk + perl, no python):
//   hotspot   -- at a curated pathogenic/oncogenic position (INFO/HOTSPOT)
//   pass      -- FILTER == PASS, survived every mask term
//   masked    -- FILTER == TOSCA_MASK, i.e. was PASS but matched a mask
//                term above (record is kept, just soft-filtered -- see
//                top of file)
//   low_conf  -- rejected by exactly ONE soft reason (weak_evidence /
//                clustered_events / haplotype) -- one borderline call from PASS
//   germline  -- rejected as germline (the large bucket; its own tier so a
//                targeted lookup can still find a suspected somatic hit)
//   rejected  -- hard artifact, or multiple reasons
// Clinical: report + review hotspot + pass + low_conf; use germline for
// targeted lookup of a specific suspected variant only.
// --report_all_tiers / --clinical no longer change this module's output
// (every record was always kept from 2026-10-16 on) -- the flags still
// work for their other effects (hotspot_rescue, f_score_beta) elsewhere.

process BCFTOOLS_POSTFILTER {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::bcftools=1.24"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' :
        'community.wave.seqera.io/library/bcftools:1.24--1c138819a4bba85c' }"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*.masked.vcf.gz"), path("*.masked.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    // calling_mode-resolved defaults (kept in sync with main.nf's
    // effectivePopafThreshold()/effectiveSnbFilter()/effectiveGnomadV4Mask()/
    // effectiveTlodMin() -- separate compilation unit, can't call those
    // directly). null override -> calling_mode decides.
    def popaf_threshold = params.popaf_threshold != null ? params.popaf_threshold : (params.calling_mode == 'strict_gdc' ? 2 : 6)
    def snb_mode        = params.snb_filter ?: ((params.calling_mode != 'strict_gdc' && !params.skip_snb_filter) ? 'vaf' : null)
    def gnomad_v4_mask_on = params.gnomad_v4_mask != null
        ? params.gnomad_v4_mask
        : ((params.calling_mode != 'strict_gdc' && !params.skip_gnomad_v4_mask
            && file("${params.ref_cache_dir}/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz").exists()) ? true : null)
    def tlod_min = params.tlod_min != null ? params.tlod_min : ((params.calling_mode != 'strict_gdc' && !params.skip_tlod_filter) ? 7 : null)
    def terms = []
    if (!params.skip_common_variant_filter)  terms << "INFO/POPAF<${popaf_threshold}"
    if (snb_mode == 'all')     terms << 'INFO/SNB=1'
    if (snb_mode == 'vaf')     terms << '(INFO/SNB=1 && FORMAT/AF<=INFO/SNB_MAX)'
    if (params.consensus_filter)        terms << '(TYPE="snp" && INFO/CONFIRMED=0)'
    if (gnomad_v4_mask_on) terms << "INFO/GNOMAD4_AF>${params.gnomad_v4_mask_af}"
    if (params.clinvar_benign_mask) terms << 'INFO/CLINVAR_BENIGN=1'
    if (tlod_min != null) terms << "INFO/TLOD<${tlod_min}"
    // only reference INFO/HOTSPOT when HOTSPOT_RESCUE actually ran (else the
    // tag isn't in the header and bcftools -e errors)
    def hs_guard  = (params.clinical || params.hotspot_rescue) ? 'INFO/HOTSPOT=0 && ' : ''
    def drop_expr = terms ? "FILTER=\"PASS\" && ${hs_guard}(${terms.join(' || ')})" : ''

    """
    N_IN=\$(bcftools view -H -f PASS ${vcf} | wc -l)

    if [ -n '${drop_expr}' ]; then
        echo ">>> post-filter: soft-mask  ${drop_expr}" >&2
        bcftools filter -e '${drop_expr}' -s TOSCA_MASK -m+ ${vcf} -O z -o tagged.vcf.gz
    else
        cp ${vcf} tagged.vcf.gz
    fi

    # add INFO/TOSCA_TIER (reads the FILTER that bcftools filter just set --
    # single source of truth, no re-derivation of the mask terms here)
    cat > tier.awk <<'TIERAWK'
BEGIN { OFS = "\\t" }
/^##INFO=<ID=TOSCA_TIER/ { next }
/^#CHROM/ {
    print "##INFO=<ID=TOSCA_TIER,Number=1,Type=String,Description=\\"Clinical review tier: hotspot|pass|masked|review|rejected\\">"
    print; next
}
/^#/ { print; next }
{
    info = \$8; f = \$7
    hs = (info ~ /(^|;)HOTSPOT(;|\$)/)
    ip = (f == "PASS" || f == "TOSCA_MASK")
    nreason = (ip ? 0 : split(f, _r, ";"))
    one_soft = (nreason == 1) && (f == "weak_evidence" || f == "clustered_events" || f == "haplotype")
    if (hs) t = "hotspot"
    else if (f == "TOSCA_MASK") t = "masked"
    else if (ip) t = "pass"
    else if (one_soft) t = "low_conf"
    else if (!ip && f ~ /(^|;)germline(;|\$)/ && f !~ /base_qual|map_qual|strand_bias|contamination|orientation|multiallelic|position|numt|n_ratio/) t = "germline"
    else t = "rejected"
    \$8 = info ";TOSCA_TIER=" t
    print
}
TIERAWK

    set -o pipefail
    bcftools view tagged.vcf.gz \\
      | mawk -f tier.awk \\
      | bgzip > ${prefix}.masked.vcf.gz
    tabix -p vcf ${prefix}.masked.vcf.gz
    rm -f tagged.vcf.gz tier.awk

    # sanity: the tiering must not have eaten the file
    bcftools view -h ${prefix}.masked.vcf.gz > /dev/null
    N_OUT=\$(bcftools view -H -f PASS ${prefix}.masked.vcf.gz | wc -l)
    N_ALL=\$(bcftools view -H ${prefix}.masked.vcf.gz | wc -l)
    [ "\$N_ALL" -ge 1 ] || { echo "FATAL: post-filter produced an empty VCF" >&2; exit 1; }
    echo ">>> post-filter: \${N_IN} -> \${N_OUT} PASS (\$N_ALL total); tiers:" >&2
    bcftools view -H ${prefix}.masked.vcf.gz | grep -oE 'TOSCA_TIER=[a-z]+' | sort | uniq -c | sed 's/^/    /' >&2 || true

    printf '"%s":\\n    bcftools: %s\\n' "${task.process}" \\
      "\$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')" > versions.yml
    """
}
