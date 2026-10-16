// modules/local/gatk4/mutect2_pon/main.nf
//
// Mutect2 run in per-normal Panel-of-Normals training mode: each normal is
// processed in tumor-only mode (no `-normal`, no `-tumor` -- the lone sample
// is treated as tumor so Mutect2 emits candidate calls, which for a normal
// are germline + technical artifacts, exactly what belongs in a PoN), no
// --panel-of-normals/--germline-resource. `--max-mnp-distance 0` is required
// by GATK's recipe: GenomicsDBImport downstream cannot ingest MNPs. Passing
// `-normal <sample>` here (as an earlier version did) makes Mutect2 treat
// the only sample as the matched normal with no tumor, so it emits zero
// records and the resulting PoN is empty. The per-sample results are
// combined downstream via GenomicsDBImport + CreateSomaticPanelOfNormals
// (see subworkflows/local/build_pon.nf). Distinct from GATK_MUTECT2
// (modules/local/gatk4/mutect2/main.nf), the frozen-core tumor-calling
// module, which this never replaces or is invoked alongside in the same
// run -- BUILD_PON is a separate, opt-in entry point only.

process GATK_MUTECT2_PON {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(bam), path(bai), path(interval_shard)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.vcf.gz")      , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi")  , emit: tbi
    tuple val(meta), path("*.vcf.gz.stats"), emit: stats
    path "versions.yml"                    , emit: versions

    script:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    // Shard-unique filename: multiple shards for the same sample must not
    // collide when staged together for the per-sample GATK_MERGEVCFS.
    def shard     = interval_shard.baseName
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    # No --interval-padding here (unlike the main GATK_MUTECT2): the scatter
    # shards from GATK_SPLITINTERVALS already tile the target exactly, so
    # padding each shard makes adjacent shards overlap ~200 bp and a variant
    # on a shard boundary gets called twice. GATK_MERGEVCFS_PON only
    # concatenates, so those duplicate records reach GenomicsDBImport, which
    # rejects them ("Incorrect cell order ... cells must be in column major
    # order" / two lines at the same genomic position). GATK's PoN recipe
    # runs Mutect2 unpadded anyway.
    gatk --java-options "-Xmx${avail_mem}M" Mutect2 \\
        -R ${fasta} \\
        -I ${bam} \\
        --max-mnp-distance 0 \\
        --native-pair-hmm-threads ${task.cpus} \\
        -L ${interval_shard} \\
        -O ${prefix}.${shard}.pon_input.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
