process fastqc {
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    cpus 2
    memory 2.GB
    tag "FastQC ${suffix} on ${name}_${lane}"

    input:
    tuple val(name), val(lane),path(fastq1), path(fastq2)
    val(suffix)

    output:
    path "fastqc_${name}_${lane}_${suffix}_logs"
    
    script:
   
    """
    mkdir fastqc_${name}_${lane}_${suffix}_logs
    fastqc -t $task.cpus -o fastqc_${name}_${lane}_${suffix}_logs -f fastq -q ${fastq1} ${fastq2}
    """
    
}