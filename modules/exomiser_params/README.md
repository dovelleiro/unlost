# exomiser_params

Generates sample-specific `application.properties` and YAML analysis configuration files for Exomiser (`PASS_ONLY`, `maxFrequency: 2.0`, `REVEL`/`MVP`/`ALPHA_MISSENSE`/`SPLICE_AI`, and `omimPrioritiser`).
It formats comma-separated HPO IDs into a valid YAML list, wires local hg38 and phenotype database paths/versions, and configures inheritance mode cutoffs (AD, AR, X-linked, and mitochondrial) alongside non-coding variant effect filters.
Decoupling configuration generation from execution enables running multiple prioritization algorithms (`phenixPrioritiser`, `hiPhivePrioritiser`) cleanly in parallel per sample.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`
* **Resources:** `5 CPUs` · `5 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, hpos, algorithm)` | `tuple` | `[val, val, val]` | Sample ID, comma-separated HPO terms, and prioritiser name (`phenixPrioritiser` or `hiPhivePrioritiser`) |
| `exomiser_data` | `path` | Directory | Path to Exomiser reference data directory |
| `exomiser_data_version` | `val` | String | Exomiser hg38/phenotype database version tag |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `config` | `tuple` | `[sample_name, application.properties, ${sample_name}.${algorithm}.yml, algorithm, hpos]` | Generated Spring properties, YAML analysis config, algorithm name, and HPO string |

## Process Code

```nextflow
process exomiser_params {
    container 'docker://dovelleiro/cbra.exomiser.lirical:0.2'
    cpus 5
    memory 5.GB
    tag "Exomiser on ${sample_name}"

    debug true

    input:
        tuple val(sample_name), val(hpos), val (algorithm)
        path (exomiser_data)
        val  (exomiser_data_version)
    
    output:
        tuple val(sample_name), path ("application.properties"), 
            path ("${sample_name}.${algorithm}.yml"), val(algorithm), val (hpos)

    script:
    """
    my_hpos=\$(echo ${hpos}|sed "s/,/\',\'/g"|sed "s/^/\'/"|sed "s/\$/\'/")
    /bin/cat > application.properties <<EOL
    exomiser.data-directory=./${exomiser_data}
    exomiser.hg38.data-version=${exomiser_data_version}
    exomiser.phenotype.data-version=${exomiser_data_version}
    exomiser.phenotype.data-directory=./${exomiser_data}/${exomiser_data_version}_phenotype
    EOL

    cat > ${sample_name}.${algorithm}.yml <<EOL
    ---
    sample:
        proband: $sample_name
        hpoIds: [\$my_hpos]
    analysis:
        analysisMode: PASS_ONLY
        inheritanceModes: {AUTOSOMAL_DOMINANT: 0.1, AUTOSOMAL_RECESSIVE_COMP_HET: 2.0, AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1, X_DOMINANT: 0.1, X_RECESSIVE_COMP_HET: 2.0, X_RECESSIVE_HOM_ALT: 0.1, MITOCHONDRIAL: 0.2}
        frequencySources: [UK10K,GNOMAD_E_AFR,GNOMAD_E_AMR,GNOMAD_E_EAS,GNOMAD_E_NFE,GNOMAD_E_SAS,GNOMAD_G_AFR,GNOMAD_G_AMR,GNOMAD_G_EAS,GNOMAD_G_NFE,GNOMAD_G_SAS]
        pathogenicitySources: [ REVEL, MVP, ALPHA_MISSENSE, SPLICE_AI ]
        steps: [geneBlacklistFilter: { },failedVariantFilter: { },alleleBalanceFilter: { },variantEffectFilter: {
            remove: [FIVE_PRIME_UTR_EXON_VARIANT,FIVE_PRIME_UTR_INTRON_VARIANT,THREE_PRIME_UTR_EXON_VARIANT,THREE_PRIME_UTR_INTRON_VARIANT,NON_CODING_TRANSCRIPT_EXON_VARIANT,UPSTREAM_GENE_VARIANT,
            INTERGENIC_VARIANT,REGULATORY_REGION_VARIANT,NON_CODING_TRANSCRIPT_INTRON_VARIANT,DOWNSTREAM_GENE_VARIANT]},
        frequencyFilter: { maxFrequency: 2.0 },
        pathogenicityFilter: { keepNonPathogenic: true },
        inheritanceFilter: { },
        omimPrioritiser: { },
        $algorithm: { }]   
    EOL
    """
}
```

## Usage Example

```nextflow
include { exomiser_params } from '../modules/exomiser_params'

workflow {
    exomiser_params(ch_hpo_algo, params.exomiser_data, params.exomiser_data_version)
}
```
