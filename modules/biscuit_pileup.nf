process BISCUIT_PILEUP {

    tag "${sample}"

    publishDir "${params.outdir}/variants/biscuit",mode:'copy',overwrite:true,pattern:'*.{bed.gz,bed.gz.tbi,vcf.gz,vcf.gz.tbi}'
    publishDir "${params.outdir}/logs/biscuit_pileup",mode:'copy',overwrite:true,pattern:'*.pileup.log'

    input:
    tuple val(sample),path(bam),path(bai)
    path fasta
    path biscuit_index_files

    output:
    tuple val(sample),path("${sample}_pileup.vcf.gz"),path("${sample}_pileup.vcf.gz.tbi"),emit:vcf,optional:true
    path "${sample}_snp.bed.gz",emit:snp,optional:true
    path "${sample}_snp.bed.gz.tbi",emit:snp_tbi,optional:true
    path "${sample}_cg.bed.gz",emit:cg,optional:true
    path "${sample}_cg.bed.gz.tbi",emit:cg_tbi,optional:true
    path "${sample}_cg_mergecg.bed.gz",emit:cg_merge,optional:true
    path "${sample}_cg_mergecg.bed.gz.tbi",emit:cg_merge_tbi,optional:true
    path "${sample}.pileup.log",emit:log

    script:
    def snp_k=params.biscuit_snp_min_cov
    def cg_k=params.biscuit_cg_min_cov
    def logdir="${params.outdir}/logs/biscuit_pileup"
    """
    mkdir -p ${logdir}
    LOG=${sample}.pileup.log
    LIVE=${logdir}/${sample}.pileup.log

    set +e
    {
        echo "sample=${sample}"
        echo "bam=${bam}"
        echo "fasta=${fasta}"
        echo "host=\$(hostname)"
        echo "started=\$(date -Is)"
        echo "cpus=${task.cpus}"
        set -x

        srun \\
            --ntasks=1 \\
            --cpus-per-task=${task.cpus} \\
            --mem-per-cpu=5632M \\
            --container-image=${params.biscuit_container} \\
            --container-mounts=${projectDir}:${projectDir} \\
            --container-workdir=\$PWD \\
            bash -c '
                set -euo pipefail
                biscuit pileup -@ ${task.cpus} -o ${sample}_pileup.vcf ${fasta} ${bam}

                biscuit vcf2bed -t snp -k ${snp_k} ${sample}_pileup.vcf > ${sample}_snp.bed

                # mergecg expects plain cg bed (no -c count columns)
                biscuit vcf2bed -t cg -k ${cg_k} ${sample}_pileup.vcf > ${sample}_cg.bed
                biscuit mergecg ${fasta} ${sample}_cg.bed > ${sample}_cg_mergecg.bed
            '

        srun \\
            --ntasks=1 \\
            --cpus-per-task=4 \\
            --mem-per-cpu=5632M \\
            --container-image=${params.samtools_container} \\
            --container-mounts=${projectDir}:${projectDir} \\
            --container-workdir=\$PWD \\
            bash -c '
                set -euo pipefail
                bgzip -@ 4 -f ${sample}_pileup.vcf
                tabix -p vcf ${sample}_pileup.vcf.gz
                bgzip -@ 4 -f ${sample}_snp.bed
                tabix -p bed ${sample}_snp.bed.gz
                bgzip -@ 4 -f ${sample}_cg.bed
                tabix -p bed ${sample}_cg.bed.gz
                bgzip -@ 4 -f ${sample}_cg_mergecg.bed
                tabix -p bed ${sample}_cg_mergecg.bed.gz
            '

        echo "finished=\$(date -Is)"
    } >"\$LOG" 2>&1
    ec=\$?
    set -e
    echo "exit=\$ec" >>"\$LOG"
    cp -f "\$LOG" "\$LIVE" || true
    exit \$ec
    """
}
