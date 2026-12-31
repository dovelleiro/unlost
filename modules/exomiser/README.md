# exomiser

Scores and prioritizes candidate variants and genes on GRCh38 using **Exomiser CLI (`v15.1.0`)** and sample HPO phenotypes.
It combines allele frequency filtering, in-silico pathogenicity predictors, and cross-species phenotype-gene association algorithms (such as `hiPhivePrioritiser` or `phenixPrioritiser`) configured via sample-specific Spring properties and YAML files.
Outputs include ranked variant-level TSVs, gene-level TSVs, and interactive HTML summaries published directly to `params.outdir_prioritization`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.wes_outdir_prioritization` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, application_properties, yml, algorithm, hpos, vcf, vcf_tbi)` | `tuple` | `[val, file, *.yml, val, val, *.vcf.gz, *.vcf.gz.tbi]` | Sample ID, Exomiser configs, prioritiser algorithm, HPOs, and filtered VCF/index |
| `exomiser_data` | `path` | Directory | Exomiser hg38 and phenotype reference databases |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `prioritized` | `tuple` | `[sample_name, algorithm, *.variants.tsv, *.genes.tsv, *.html]` | Variant-level TSV, gene-level TSV, and interactive HTML report per algorithm |

## Process Code

```nextflow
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
```

## Usage Example

```nextflow
include { exomiser } from '../modules/exomiser'

workflow {
    exomiser(exomiser_input_ch, params.exomiser_data)
}
```
