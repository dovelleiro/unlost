# exomiser_params

Generates sample-specific `application.properties` and YAML analysis configuration files for Exomiser (`PASS_ONLY`, `maxFrequency: 2.0`, `REVEL`/`MVP`/`ALPHA_MISSENSE`/`SPLICE_AI`, and `omimPrioritiser`).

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

## Usage Example

```nextflow
include { exomiser_params } from '../modules/exomiser_params'

workflow {
    exomiser_params(ch_hpo_algo, params.exomiser_data, params.exomiser_data_version)
}
```
