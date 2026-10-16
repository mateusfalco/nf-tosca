// subworkflows/local/prepare_references.nf

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPARE_GDC_FASTA  } from '../../modules/local/custom/prepare_fasta/main'
include { FETCH_GATK_VCFS    } from '../../modules/local/custom/fetch_gatk_vcfs/main'
include { PREPARE_VCFS       } from '../../modules/local/custom/prepare_vcfs/main'
include { SANITIZE_LOCAL_PON } from '../../modules/local/custom/sanitize_local_pon/main'
include { SANITIZE_LOCAL_GNOMAD_V4 } from '../../modules/local/custom/sanitize_local_gnomad_v4/main'
include { SANITIZE_LOCAL_GNOMAD_V4 as SANITIZE_GNOMAD_V4_MASK } from '../../modules/local/custom/sanitize_local_gnomad_v4/main'
include { PREPARE_TARGET_BED } from '../../modules/local/custom/prepare_target_bed/main'

include { BWA_INDEX          } from '../../modules/local/bwa/index/main'
include { SAMTOOLS_FAIDX     } from '../../modules/local/samtools/faidx/main'
include { GATK_DICT          } from '../../modules/local/gatk4/createdictionary/main'
include { GATK_BWAMEMINDEXIMAGECREATOR } from '../../modules/local/gatk4/bwamemindeximagecreator/main'

// refs_source == 'ghcr': pull pre-built, zstd-compressed OCI artifacts
// instead of fetching + indexing from upstream URLs. Two instances so the
// genome and gatk-vcfs bundles pull + decompress in parallel.
include { FETCH_REF_BUNDLE as FETCH_GENOME_BUNDLE } from '../../modules/local/custom/fetch_ref_bundle/main'
include { FETCH_REF_BUNDLE as FETCH_VCFS_BUNDLE   } from '../../modules/local/custom/fetch_ref_bundle/main'
include { FETCH_REF_BUNDLE as FETCH_BWA_IMG_BUNDLE } from '../../modules/local/custom/fetch_ref_bundle/main'
include { FETCH_REF_BUNDLE as FETCH_GNOMAD_V4_MASK_BUNDLE } from '../../modules/local/custom/fetch_ref_bundle/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW DEFINITION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow PREPARE_REFERENCES {
    take:
    ch_target_bed     // channel: path(bed)
    ch_fasta_url      // channel: val  (params.fasta_url -- used only when refs_source == 'url')
    ch_dbsnp_url      // channel: val
    ch_pon_url        // channel: val
    ch_pon_tbi_url    // channel: val
    ch_gnomad_url     // channel: val
    ch_gnomad_tbi_url // channel: val
    ch_contam_url     // channel: val
    ch_contam_tbi_url // channel: val
    ch_mills_url      // channel: val
    ch_mills_tbi_url  // channel: val

    main:
    ch_versions = Channel.empty()

    // ------------------------------------------------------------------------
    // 1. Sanitize Target BED (identical in both reference-source modes)
    // ------------------------------------------------------------------------
    if (params.target_bed) {
        PREPARE_TARGET_BED(ch_target_bed)
        ch_clean_bed = PREPARE_TARGET_BED.out.bed
        ch_versions  = ch_versions.mix(PREPARE_TARGET_BED.out.versions)
    } else {
        ch_clean_bed = Channel.value([])
    }

    if (params.refs_source == 'ghcr') {
        // --------------------------------------------------------------------
        // 2a. GHCR bundles (default). One `oras pull` + `zstd -T0` extract per
        //     bundle, run in parallel. Skips the GDC FASTA download, the
        //     BWA index build (~40 min), .fai/.dict, and the GATK-VCF
        //     fetch + re-sanitize. See docs/reference-bundles.md.
        // --------------------------------------------------------------------
        FETCH_GENOME_BUNDLE(
            Channel.value("${params.refs_registry}/${params.refs_genome_tag}"),
            Channel.value('genome')
        )
        FETCH_VCFS_BUNDLE(
            Channel.value("${params.refs_registry}/${params.refs_vcfs_tag}"),
            Channel.value('gatk-vcfs')
        )
        ch_versions = ch_versions
            .mix(FETCH_GENOME_BUNDLE.out.versions)
            .mix(FETCH_VCFS_BUNDLE.out.versions)

        // Genome bundle layout: <root>/GRCh38.d1.vd1.fa(.fai), GRCh38.d1.vd1.dict,
        // bwa/GRCh38.d1.vd1.fa.{amb,ann,bwt,pac,sa}
        // .out.dir is a value channel (both process inputs are value channels),
        // so it can be .map'd into several downstream channels directly.
        ch_genome = FETCH_GENOME_BUNDLE.out.dir
        ch_fasta            = ch_genome.map { d -> file("${d}/GRCh38.d1.vd1.fa") }
        ch_fai_from_bundle  = ch_genome.map { d -> file("${d}/GRCh38.d1.vd1.fa.fai") }
        ch_dict_from_bundle = ch_genome.map { d -> file("${d}/GRCh38.d1.vd1.dict") }
        ch_bwa_from_bundle  = ch_genome.map { d -> file("${d}/bwa") }

        // Explicit --fai / --dict / --bwa_index still win, same as the url path.
        ch_fai       = params.fai       ? Channel.fromPath(params.fai).first()       : ch_fai_from_bundle
        ch_dict      = params.dict      ? Channel.fromPath(params.dict).first()      : ch_dict_from_bundle
        ch_bwa_index = params.bwa_index ? Channel.fromPath(params.bwa_index).first() : ch_bwa_from_bundle

        // gatk-vcfs bundle layout: <root>/{dbsnp,pon,gnomad,contam,mills}.canonical.vcf.gz(.tbi)
        // -- same filenames PREPARE_VCFS emits, so downstream is identical.
        ch_vcfs = FETCH_VCFS_BUNDLE.out.dir
        ch_dbsnp       = ch_vcfs.map { d -> tuple(file("${d}/dbsnp.canonical.vcf.gz"),  file("${d}/dbsnp.canonical.vcf.gz.tbi")) }
        ch_pon_default = ch_vcfs.map { d -> tuple(file("${d}/pon.canonical.vcf.gz"),    file("${d}/pon.canonical.vcf.gz.tbi")) }
        ch_gnomad      = ch_vcfs.map { d -> tuple(file("${d}/gnomad.canonical.vcf.gz"), file("${d}/gnomad.canonical.vcf.gz.tbi")) }
        ch_contam      = ch_vcfs.map { d -> tuple(file("${d}/contam.canonical.vcf.gz"), file("${d}/contam.canonical.vcf.gz.tbi")) }
        ch_mills       = ch_vcfs.map { d -> tuple(file("${d}/mills.canonical.vcf.gz"),  file("${d}/mills.canonical.vcf.gz.tbi")) }

    } else {
        // --------------------------------------------------------------------
        // 2b. Fetch + build from upstream URLs (--refs_source url). The
        //     original path: unchanged behaviour, fully equivalent output.
        // --------------------------------------------------------------------
        PREPARE_GDC_FASTA(ch_fasta_url)
        ch_fasta = PREPARE_GDC_FASTA.out.fasta
        ch_versions = ch_versions.mix(PREPARE_GDC_FASTA.out.versions)

        // FASTA index (.fai)
        if (params.fai) {
            ch_fai = Channel.fromPath(params.fai).first()
        } else {
            SAMTOOLS_FAIDX(ch_fasta)
            ch_fai = SAMTOOLS_FAIDX.out.fai
            ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions)
        }

        // Sequence dictionary (.dict)
        if (params.dict) {
            ch_dict = Channel.fromPath(params.dict).first()
        } else {
            GATK_DICT(ch_fasta)
            ch_dict = GATK_DICT.out.dict
            ch_versions = ch_versions.mix(GATK_DICT.out.versions)
        }

        // BWA index directory
        if (params.bwa_index) {
            ch_bwa_index = Channel.fromPath(params.bwa_index).first()
        } else {
            BWA_INDEX(ch_fasta)
            ch_bwa_index = BWA_INDEX.out.index
            ch_versions = ch_versions.mix(BWA_INDEX.out.versions)
        }

        // Fetch (network) then sanitize (CPU) the GATK VCFs -- kept as two
        // stages so the download and the chr-name canonicalization don't
        // block each other.
        FETCH_GATK_VCFS(
            ch_dbsnp_url,
            ch_pon_url,
            ch_pon_tbi_url,
            ch_gnomad_url,
            ch_gnomad_tbi_url,
            ch_contam_url,
            ch_contam_tbi_url,
            ch_mills_url,
            ch_mills_tbi_url
        )

        PREPARE_VCFS(
            FETCH_GATK_VCFS.out.dbsnp,
            FETCH_GATK_VCFS.out.pon,
            FETCH_GATK_VCFS.out.pon_tbi,
            FETCH_GATK_VCFS.out.gnomad,
            FETCH_GATK_VCFS.out.gnomad_tbi,
            FETCH_GATK_VCFS.out.contam,
            FETCH_GATK_VCFS.out.contam_tbi,
            FETCH_GATK_VCFS.out.mills,
            FETCH_GATK_VCFS.out.mills_tbi
        )
        ch_versions = ch_versions.mix(PREPARE_VCFS.out.versions)

        ch_dbsnp       = PREPARE_VCFS.out.dbsnp
        ch_pon_default = PREPARE_VCFS.out.pon
        ch_gnomad      = PREPARE_VCFS.out.gnomad
        ch_contam      = PREPARE_VCFS.out.contam
        ch_mills       = PREPARE_VCFS.out.mills
    }

    // ------------------------------------------------------------------------
    // 3. PoN source selection (identical in both modes): the bundled/fetched
    //    default PoN unless the user supplied a local one via --pon_local
    //    (e.g. built with `--mode build_pon`). The local PoN is canonicalized
    //    the same way and cached under a distinct filename, so switching never
    //    clobbers the default's storeDir copy. Everything downstream
    //    (GATK_MUTECT2's --panel-of-normals) is identical either way.
    // ------------------------------------------------------------------------
    // 3b. GATK BWA-mem index image -- ONLY fetched/built when
    //     GATK_FILTERALIGNMENTARTIFACTS actually needs it (strict_gdc
    //     default since 2026-10-16, tosca_improved off by default since
    //     2026-10-04; an explicit --filter_alignment_artifacts true/false
    //     overrides either way). Ternary kept in sync with main.nf's
    //     effectiveFilterAlignmentArtifacts() and workflows/tosca.nf's
    //     identical `run_faa` local -- separate compilation units, can't
    //     share a function.
    //
    //     refs_source=='ghcr': pull the pre-built opt-in `bwa-img` bundle
    //     (one `oras pull`, same chunked-parallel mechanism as
    //     genome/gatk-vcfs/vep) instead of paying the ~90-150 min local
    //     BWT-construction cost. --bwa_img always wins if set (same
    //     override pattern as --fai/--dict/--bwa_index). refs_source=='url'
    //     has no bundle to pull, so it always builds locally there.
    // ------------------------------------------------------------------------
    // .toString() comparison, not a bare truthiness/null check -- see
    // main.nf's effectiveFilterAlignmentArtifacts() (found 2026-10-03: a CLI
    // `--filter_alignment_artifacts false` arrives as the STRING "false",
    // truthy in Groovy). tosca_improved default OFF since 2026-10-04;
    // strict_gdc default ON since 2026-10-16 -- see
    // effectiveFilterAlignmentArtifacts()'s comment.
    def faa_param = params.filter_alignment_artifacts
    def run_faa = (faa_param != null) ? !(faa_param.toString() == 'false') : (params.calling_mode == 'strict_gdc')
    if (run_faa) {
        if (params.bwa_img) {
            ch_bwa_img = Channel.fromPath(params.bwa_img, checkIfExists: true).first()
        } else if (params.refs_source == 'ghcr') {
            // Unlike the genome/gatk-vcfs bundles (mandatory -- the pipeline
            // cannot proceed without them), the bwa-img bundle is a pure
            // performance shortcut: FETCH_BWA_IMG_BUNDLE has its own
            // errorStrategy 'ignore' override (conf/modules.config), so if
            // the bundle is ever missing/private/unreachable, this task
            // fails quietly and .out.dir emits nothing (it's a value
            // channel -- both its inputs are -- so a failed single task
            // means zero items, not a hang) instead of killing the run.
            // Detect that with .ifEmpty(false) and fall back to building
            // the image locally, exactly like refs_source=='url' always
            // does. Confirmed empirically 2026-09-30: this bundle was
            // referenced in params but never actually published.
            FETCH_BWA_IMG_BUNDLE(
                Channel.value("${params.refs_registry}/${params.refs_bwa_img_tag}"),
                Channel.value('bwa-img')
            )
            ch_versions = ch_versions.mix(FETCH_BWA_IMG_BUNDLE.out.versions)

            ch_bwa_img_bundle = FETCH_BWA_IMG_BUNDLE.out.dir
                .map { d -> file("${d}/GRCh38.d1.vd1.fa.img") }
                .ifEmpty(false)

            // Gate GATK_BWAMEMINDEXIMAGECREATOR on the bundle fetch having
            // come back empty -- .combine() with a 0-or-1-item channel
            // only fires when the gate emits, so this never runs when the
            // bundle succeeded.
            GATK_BWAMEMINDEXIMAGECREATOR(
                ch_fasta.combine(ch_bwa_img_bundle.filter { it == false }).map { fasta, gate -> fasta },
                ch_bwa_index
            )
            ch_versions = ch_versions.mix(GATK_BWAMEMINDEXIMAGECREATOR.out.versions)

            ch_bwa_img = ch_bwa_img_bundle.filter { it != false }
                .mix(GATK_BWAMEMINDEXIMAGECREATOR.out.img)
        } else {
            GATK_BWAMEMINDEXIMAGECREATOR(ch_fasta, ch_bwa_index)
            ch_bwa_img  = GATK_BWAMEMINDEXIMAGECREATOR.out.img
            ch_versions = ch_versions.mix(GATK_BWAMEMINDEXIMAGECREATOR.out.versions)
        }
    } else {
        ch_bwa_img = Channel.value([])
    }

    if (params.pon_local) {
        // .first() -> value channel, so SANITIZE_LOCAL_PON's output is also a
        // value channel and the downstream scattered GATK_MUTECT2 reuses the
        // PoN across every shard. The source path string rides alongside the
        // file so the module's storeDir cache key can be derived from it
        // (not from pon_vcf.name) -- see that module's comment (same
        // basename-collision trap as SANITIZE_LOCAL_GNOMAD_V4, fixed here
        // 2026-10-06).
        SANITIZE_LOCAL_PON(
            Channel.fromPath(params.pon_local, checkIfExists: true)
                .map { f -> [f, params.pon_local.toString()] }
                .first()
        )
        ch_pon      = SANITIZE_LOCAL_PON.out.pon
        ch_versions = ch_versions.mix(SANITIZE_LOCAL_PON.out.versions)
    } else {
        ch_pon = ch_pon_default
    }

    // ------------------------------------------------------------------------
    // 3c. gnomAD v4 as Mutect2's OWN --germline-resource (--gnomad_v4_local).
    //     CLOSED NEGATIVE on both releases tried (docs/next-accuracy-frontiers-2026-09.md
    //     §2b/§2c): exomes-release swap F1 0.77->0.35, joint-release swap F1
    //     0.77->0.49 (worse -- more raw sites doesn't fix whatever
    //     AF-semantics mismatch makes gnomAD v4 unsuitable as Mutect2's own
    //     germline-resource). Kept for completeness/manual experimentation
    //     only -- never a calling_mode default. See 3d below for the
    //     validated-positive alternative.
    // ------------------------------------------------------------------------
    if (params.gnomad_v4_local) {
        SANITIZE_LOCAL_GNOMAD_V4(
            Channel.fromPath(params.gnomad_v4_local, checkIfExists: true)
                .map { f -> [f, params.gnomad_v4_local.toString()] }
                .first()
        )
        ch_gnomad   = SANITIZE_LOCAL_GNOMAD_V4.out.gnomad
        ch_versions = ch_versions.mix(SANITIZE_LOCAL_GNOMAD_V4.out.versions)
    }

    // ------------------------------------------------------------------------
    // 3d. gnomAD v4 as a SUPPLEMENTARY external mask (--gnomad_v4_mask).
    //     Unlike 3c, this never touches Mutect2's own calling/POPAF -- the
    //     2017 resource keeps driving the actual variant calling. The
    //     sanitized file here is only used post-hoc (GNOMAD_V4_MASK in
    //     workflows/tosca.nf) to ADD an INFO/GNOMAD4_AF annotation and an
    //     extra optional drop term, so it can only catch additional FPs,
    //     never lose the 2017 resource's coverage.
    //
    //     tosca_improved DEFAULT since 2026-09-21 (SEQC2-validated positive
    //     on both tissues, zero TP cost -- docs/next-accuracy-frontiers-2026-09.md
    //     §2c). Ternary kept in sync with main.nf's effectiveGnomadV4Mask()
    //     -- separate compilation unit, can't share a function: an explicit
    //     --gnomad_v4_mask always wins, else auto-resolved to the joint
    //     resource's well-known ref_cache path IF it exists locally, else
    //     (refs_source == 'ghcr' only, 2026-09-30) fetched automatically as
    //     the tosca-ref-gnomad-v4-joint bundle -- never on strict_gdc or
    //     with --skip_gnomad_v4_mask.
    //
    //     Unlike bwa-img (3b above), a missing/unreachable bundle has NO
    //     local-build fallback: scripts/build_gnomad_v4_resource.sh is an
    //     8-12h, ~230GB-bandwidth manual one-time build, not something a
    //     pipeline run can do inline. FETCH_GNOMAD_V4_MASK_BUNDLE gets the
    //     same errorStrategy 'ignore' override as FETCH_BWA_IMG_BUNDLE
    //     (conf/modules.config), so on failure the channel just comes back
    //     empty and the mask stays off -- identical to the pre-2026-09-30
    //     behavior when the local file was simply absent, never a hard
    //     failure.
    // ------------------------------------------------------------------------
    def default_gnomad_v4_mask_path = "${params.ref_cache_dir}/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz"
    def want_gnomad_v4_mask_fetch = params.gnomad_v4_mask == null &&
        params.calling_mode != 'strict_gdc' && !params.skip_gnomad_v4_mask &&
        params.refs_source == 'ghcr' && !file(default_gnomad_v4_mask_path).exists()

    ch_gnomad_v4_mask_fetched = Channel.value(false)
    if (want_gnomad_v4_mask_fetch) {
        FETCH_GNOMAD_V4_MASK_BUNDLE(
            Channel.value("${params.refs_registry}/${params.refs_gnomad_v4_tag}"),
            Channel.value('gnomad-v4-joint')
        )
        ch_versions = ch_versions.mix(FETCH_GNOMAD_V4_MASK_BUNDLE.out.versions)
        ch_gnomad_v4_mask_fetched = FETCH_GNOMAD_V4_MASK_BUNDLE.out.dir
            .map { d -> file("${d}/gnomad.v4.1.af_only.hg38.vcf.gz") }
            .ifEmpty(false)
    }

    def resolved_gnomad_v4_mask = params.gnomad_v4_mask != null
        ? params.gnomad_v4_mask
        : ((params.calling_mode != 'strict_gdc' && !params.skip_gnomad_v4_mask && file(default_gnomad_v4_mask_path).exists())
            ? default_gnomad_v4_mask_path
            : null)
    ch_gnomad_v4_mask = Channel.value([file('NO_FILE'), file('NO_FILE')])
    if (resolved_gnomad_v4_mask) {
        SANITIZE_GNOMAD_V4_MASK(
            Channel.fromPath(resolved_gnomad_v4_mask, checkIfExists: true)
                .map { f -> [f, resolved_gnomad_v4_mask.toString()] }
                .first()
        )
        ch_gnomad_v4_mask = SANITIZE_GNOMAD_V4_MASK.out.gnomad
        ch_versions       = ch_versions.mix(SANITIZE_GNOMAD_V4_MASK.out.versions)
    } else if (want_gnomad_v4_mask_fetch) {
        // Bundle fetch was attempted above; feed it through the same
        // sanitizer only if it actually came back non-empty (0 items if the
        // fetch was ignored -- SANITIZE_GNOMAD_V4_MASK then simply never
        // runs, not an error). Either way .ifEmpty() below guarantees
        // ch_gnomad_v4_mask still ends up with exactly one item: the real
        // sanitized output, or the same NO_FILE placeholder tuple the
        // mask-off case uses everywhere else.
        SANITIZE_GNOMAD_V4_MASK(
            ch_gnomad_v4_mask_fetched.filter { it != false }
                .map { f -> [f, "ghcr:${params.refs_gnomad_v4_tag}".toString()] }
        )
        ch_gnomad_v4_mask = SANITIZE_GNOMAD_V4_MASK.out.gnomad
            .ifEmpty([file('NO_FILE'), file('NO_FILE')])
        ch_versions       = ch_versions.mix(SANITIZE_GNOMAD_V4_MASK.out.versions)
    }

    emit:
    fasta      = ch_fasta
    target_bed = ch_clean_bed
    fai        = ch_fai
    dict       = ch_dict
    bwa_index  = ch_bwa_index
    bwa_img    = ch_bwa_img

    // Export sanitized VCF tuples
    dbsnp      = ch_dbsnp
    pon        = ch_pon
    gnomad     = ch_gnomad
    gnomad_v4_mask = ch_gnomad_v4_mask
    contam     = ch_contam
    mills      = ch_mills

    versions   = ch_versions
}
