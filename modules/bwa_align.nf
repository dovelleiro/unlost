process bwa_align {
    container 'docker://dovelleiro/cbra.exome:0.1'
    tag "${name}_${lane}"
    cpus 5
    memory 15.GB   // For each cpu, 4 Gb of RAM

    input:
    tuple val(name), val(lane), path(r1), path(r2)
    path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)

    output:
    tuple val(name), path("${name}_${lane}.bam")

    script:
    // Assign unique ID per lane, but keep SM (Sample) identical for merging
    def rg = "@RG\\tID:${name}_${lane}\\tSM:${name}\\tPL:ILLUMINA"
    def fasta = "${gatkbundle}/Homo_sapiens_assembly38.fasta" 
    """
    bwa mem -t ${task.cpus} -R "${rg}" ${fasta} ${r1} ${r2} | \
        samtools sort -@ ${task.cpus} -o ${name}_${lane}.bam -
    """
}
