process trim_galore{
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    cpus 6
    memory 4.GB
    tag "Trim_galore raw on ${name}_${lane}"

    input:
    tuple val(name), val(lane),path(fastq1), path(fastq2)

    output:
    tuple val(name), val(lane), path("${name}_${lane}_val_1.fq.gz"), 
          path("${name}_${lane}_val_2.fq.gz")

    script:
    """
    trim_galore --cores 2 --stringency 3 --basename ${name}_${lane} \
    --paired  ${fastq1} ${fastq2} 
    """

}
