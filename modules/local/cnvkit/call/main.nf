// modules/local/cnvkit/call/main.nf
//
// --call_cnv (opt-in, tosca_improved only -- not offered under strict_gdc,
// which is about matching GDC's actual production algorithm, and GDC's
// somatic MAF workflow this pipeline replicates does not include CNV
// calling). Tumor-only copy-number calling via CNVkit, entirely
// independent of the SNV/indel calling chain -- its output never touches
// ch_calls / the MAF.
//
// Tumor-only, flat-reference mode (`batch -n` with no normal BAMs): builds
// a GC/mappability-corrected reference purely from the target regions'
// own sequence composition, not from a panel of normals. This works
// immediately, with any capture kit, at some cost to accuracy relative to
// a real pooled-normal reference -- there is no PoN-based reference mode
// yet (see docs -- a natural follow-up reusing the same normals this
// pipeline already collects for the Mutect2 PoN).
//
// `-m hybrid` (CNVkit's WES/targeted-panel mode) auto-computes antitarget
// (off-target) bins from the accessible genome outside --target-bed. If
// the capture kit has no CNV backbone / off-target probes, off-target
// coverage is sparse/absent and CNVkit's own binning adapts (wider
// antitarget bins, or the antitarget signal simply contributes less) --
// no separate "does my kit have backbone probes" parameter is needed, and
// none is exposed here. Resolution on such kits is limited to gene/
// arm-level events; document this, don't hide it.
//
// Sanity-checked 2026-09-15 on the real HCC1395 FF sample (outside the
// pipeline, same command shape): 434 segments genome-wide, 0.455% of bins
// flagged significant by cnvkit's own bin-level test -- a plausible
// result, not the "everything non-diploid" noise the tiny synthetic chr21
// smoke-test sample produced (that was an artifact of the smoke sample
// being small/non-representative, not a module bug). 77.6% of the 434
// segments were still non-diploid; HCC1395 (triple-negative breast cancer)
// is independently known to be highly aneuploid, so this is plausible but
// NOT independently validated against a CNV truth set the way SNV/indel
// calling is against SEQC2 -- treat --call_cnv output as exploratory/
// qualitative (large-scale gains/losses), not a validated quantitative
// caller, until it's checked against ground truth or upgraded to a
// PoN-based reference.
//
// CNVkit's own I/O expects BAM, not CRAM (`batch --help`: "Mapped sequence
// reads (.bam)") -- convert once, same pattern as LOFREQ_CALL.

process CNVKIT_CALL {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::cnvkit=0.9.14"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cnvkit:0.9.14--pyhdfd78af_0' :
        'quay.io/biocontainers/cnvkit:0.9.14--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai
    path target_bed   // path(bed) or [] for whole-genome (CNVkit wgs mode)

    output:
    tuple val(meta), path("*.cnr")                              , emit: cnr
    tuple val(meta), path("*.call.cns")                         , emit: cns
    tuple val(meta), path("*.cnv.vcf.gz"), path("*.cnv.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def have_bed = target_bed && target_bed.name != '[]' && target_bed.name != 'NO_FILE'
    // hybrid capture (WES/panel) needs -t; without one, fall back to
    // CNVkit's own WGS mode (whole-genome accessible regions, no target
    // restriction) rather than erroring -- --call_cnv works either way.
    def method_args = have_bed ? "-m hybrid -t ${target_bed}" : "-m wgs"
    """
    samtools view -@ ${task.cpus} -b -T ${fasta} -o aln.bam ${cram}
    samtools index -@ ${task.cpus} aln.bam

    # -n with no filenames -> tumor-only flat reference (no normal panel).
    cnvkit.py batch aln.bam \\
        -n \\
        ${method_args} \\
        -f ${fasta} \\
        -d cnvkit_out \\
        -p ${task.cpus} \\
        --drop-low-coverage
    rm -f aln.bam aln.bam.bai

    SEGFILE=\$(ls cnvkit_out/*.cns | head -1)
    cnvkit.py call "\$SEGFILE" -o ${prefix}.call.cns

    cnvkit.py export vcf ${prefix}.call.cns -i ${meta.id} -o ${prefix}.cnv.vcf
    bgzip ${prefix}.cnv.vcf
    tabix -p vcf ${prefix}.cnv.vcf.gz

    CNRFILE=\$(ls cnvkit_out/*.cnr | head -1)
    cp "\$CNRFILE" ${prefix}.cnr

    N_SEG=\$(grep -vc '^chromosome' ${prefix}.call.cns || true)
    N_ALT=\$(awk -F'\\t' 'NR>1 && \$NF!=2' ${prefix}.call.cns | wc -l)
    echo ">>> CNVkit (tumor-only, flat reference): \$N_SEG segment(s), \$N_ALT non-diploid (gain/loss)" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version 2>&1 | tail -1)
    END_VERSIONS
    """
}
