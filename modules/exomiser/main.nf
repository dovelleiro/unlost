process exomiser{
    container 'docker://dovelleiro/cbra.exomiser.lirical:0.2'
    publishDir params.wes_outdir_prioritization, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "Exomiser on ${sample_name}"


    input:
        tuple   val(sample_name), path (application_properties), path (yml), 
                val (algorithm), val (hpos), path (vcf), path (vcf_tbi)
        path (exomiser_data)
    
    output:
        tuple val(sample_name), val(algorithm),
              path ("${sample_name}_exomiser_${algorithm}.variants.tsv"), 
              path ("${sample_name}_exomiser_${algorithm}.genes.tsv"), 
              path ("${sample_name}_exomiser_${algorithm}.html")
    
    script:
   
    """
    cp ${yml} ${sample_name}.yml
    java -Xmx8g -XX:ParallelGCThreads=1 -XX:-UsePerfData \
        -Dspring.config.location=application.properties \
        --sun-misc-unsafe-memory-access=allow \
        -jar /exomiser/exomiser-cli-15.1.0.jar analyse \
        --output-directory . \
        --output-format HTML,TSV_GENE,TSV_VARIANT \
        --assembly hg38 --vcf ${vcf} \
        --output-filename ${sample_name}_exomiser_${algorithm} --analysis ${sample_name}.yml 
    """
}
