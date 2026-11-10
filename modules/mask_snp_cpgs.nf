process MASK_SNP_CPGS {

    tag "${sample}"

    publishDir "${params.outdir}/methylation/methyldackel_snpmasked",mode:'copy',overwrite:true

    input:
    tuple val(sample),path(bedgraph),path(snp_bed)

    output:
    tuple val(sample),path("${sample}_CpG.snpmasked.bedGraph"),emit:cpg
    path "${sample}_snp_mask.tsv",emit:summary

    script:
    if (params.use_pyxis_srun) {
        """
        srun \\
            --ntasks=1 \\
            --cpus-per-task=${task.cpus} \\
            --mem-per-cpu=5632M \\
            --container-image=${params.python_container} \\
            --container-mounts=${projectDir}:${projectDir} \\
            --container-workdir=\$PWD \\
            python ${projectDir}/scripts/mask_snp_cpgs.py \\
                --bedgraph ${bedgraph} \\
                --snp ${snp_bed} \\
                --out ${sample}_CpG.snpmasked.bedGraph \\
                --summary ${sample}_snp_mask.tsv \\
                --sample ${sample}
        """
    } else {
        """
        python3 ${projectDir}/scripts/mask_snp_cpgs.py \\
            --bedgraph ${bedgraph} \\
            --snp ${snp_bed} \\
            --out ${sample}_CpG.snpmasked.bedGraph \\
            --summary ${sample}_snp_mask.tsv \\
            --sample ${sample}
        """
    }
}
