// modules/local/lofreq/call/main.nf
//
// Second, independent tumor-only caller for the consensus experiment
// (params.second_caller == 'lofreq'). LoFreq's Poisson-binomial model
// shares nothing with Mutect2's haplotype/somatic-probability approach, so
// `Mutect2_PASS ∩ LoFreq_PASS` is a genuine two-caller agreement -- the
// "pass only robust calls" idea. See validation/consensus/ and
// docs/gdc-reproducibility.md.
//
// SNV-only: `--call-indels` needs a `lofreq indelqual` pre-pass that
// rewrites the whole (CRAM-sized) alignment; the consensus question is
// about SNV precision (indels are ~5% of calls and small-N in the truth
// set), so this stays lean. Runs on the post-BQSR CRAM directly (LoFreq
// reads CRAM given -f). LoFreq applies its own default quality/coverage
// filters, so the output FILTER column is already meaningful.

process LOFREQ_CALL {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::lofreq=2.1.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/lofreq:2.1.5--py38h794fc9e_10' :
        'quay.io/biocontainers/lofreq:2.1.5--py38h794fc9e_10' }"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai
    path target_bed   // path(bed) or [] for whole-genome

    output:
    tuple val(meta), path("*.lofreq.vcf.gz"), path("*.lofreq.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bed_arg = (target_bed && target_bed.name != '[]' && target_bed.name != 'NO_FILE') ? "${target_bed}" : ""
    """
    # lofreq call-parallel (a python wrapper) only accepts BAM -- it rejects
    # CRAM ("Couldn't determine BAM file"). Convert the post-BQSR CRAM once.
    # samtools ships in the lofreq biocontainer.
    samtools view -@ ${task.cpus} -b -T ${fasta} -o aln.bam ${cram}
    samtools index -@ ${task.cpus} aln.bam

    REGION=""
    if [ -n "${bed_arg}" ]; then
        # call-parallel spawns ONE job per -l interval; a padded exome BED
        # has ~300k -> ~300k process launches -> days. Merge intervals within
        # 1 Mb into gene-block regions (~300). The read-free gaps between
        # exons cost LoFreq ~nothing on WES data. (No bedtools in the
        # container -> awk.)
        sort -k1,1 -k2,2n ${bed_arg} \\
          | awk 'BEGIN{OFS="\\t"}
                 { if(\$1==c && \$2<=e+1000000){ if(\$3>e) e=\$3 }
                   else { if(c!="") print c,s,e; c=\$1; s=\$2; e=\$3 } }
                 END{ if(c!="") print c,s,e }' > lofreq_regions.bed
        REGION="-l lofreq_regions.bed"
        echo ">>> LoFreq regions: \$(wc -l < lofreq_regions.bed) (merged from \$(wc -l < ${bed_arg}))" >&2
    fi

    # LoFreq applies its own default quality/coverage filter afterwards.
    lofreq call-parallel \\
        --pp-threads ${task.cpus} \\
        -f ${fasta} \\
        \$REGION \\
        ${args} \\
        -o ${prefix}.lofreq.raw.vcf \\
        aln.bam
    rm -f aln.bam aln.bam.bai lofreq_regions.bed

    # LoFreq wrote its own default filters; keep PASS + its filter labels,
    # just bgzip/index.
    bgzip -c ${prefix}.lofreq.raw.vcf > ${prefix}.lofreq.vcf.gz
    tabix -p vcf ${prefix}.lofreq.vcf.gz
    rm -f ${prefix}.lofreq.raw.vcf

    N=\$(zcat ${prefix}.lofreq.vcf.gz | grep -vc '^#' || true)
    P=\$(zcat ${prefix}.lofreq.vcf.gz | grep -v '^#' | awk -F'\\t' '\$7=="PASS"' | wc -l)
    echo ">>> LoFreq: \$N calls (\$P PASS)" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        lofreq: \$( lofreq version 2>&1 | sed -n 's/^version: //p' | head -1 )
        samtools: \$( samtools --version 2>&1 | sed -n 's/^samtools //p' | head -1 )
    END_VERSIONS
    """
}
