// modules/local/gatk4/bwamemindeximagecreator/main.nf
//
// One-time build of the GATK-native BWA-mem index image (a single .img file
// encoding the FM-index) required by GATK_FILTERALIGNMENTARTIFACTS. Distinct
// from the plain `bwa index` files (.amb/.ann/.bwt/.pac/.sa) -- GATK's own
// realignment engine reads this packed format, not the raw bwa files.
//
// Slow (~90-150 min single-threaded BWT construction on a full human genome,
// no faster with more CPUs -- GATK's wrapper doesn't expose bwa's -t), so it
// is storeDir-cached exactly like BWA_INDEX: built once per reference,
// reused by every subsequent run/sample. See docs/gdc-reproducibility.md
// ("FilterAlignmentArtifacts" section) for the accuracy case.
process GATK_BWAMEMINDEXIMAGECREATOR {
    label 'process_medium'

    storeDir "${params.ref_cache_dir}/gatk_bwa_index_image"

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    path fasta   // the reference FASTA (co-staged with `index` below)
    path index   // dir/files from BWA_INDEX or the genome bundle's bwa/ subdir --
                 // staged into the same work dir so GATK finds fasta.{amb,ann,bwt,pac,sa} alongside fasta

    output:
    path "*.img"        , emit: img
    path "versions.yml" , emit: versions

    script:
    """
    gatk BwaMemIndexImageCreator -I ${fasta} -O ${fasta}.img

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version 2>&1 | grep -i version | sed 's/.*(GATK) v//')
    END_VERSIONS
    """
}
