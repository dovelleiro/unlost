# Usage & Execution Profiles

## Input Samplesheet
Prepare a comma-separated file (`samplesheet.csv`) linking each proband's sequencing reads with their Human Phenotype Ontology (HPO) terms:

```csv
sample,fastq_1,fastq_2,phenotype_hpo
PROBAND_01,/data/proband_R1.fastq.gz,/data/proband_R2.fastq.gz,HP:0001250;HP:0001263
```

## Choosing an Execution Profile

=== "Local Workstation"
    Runs processes locally using available CPU and memory limits defined in `nextflow.config`:
    ```bash
    nextflow run main.nf \
        -profile apptainer,workstation \
        --sif_dir containers \
        --input samplesheet.csv \
        --outdir results
    ```

=== "Slurm HPC Cluster"
    Submits jobs automatically to your Slurm scheduler queue:
    ```bash
    nextflow run main.nf \
        -profile apptainer,slurm \
        --sif_dir /shared/cluster/path/containers \
        --input samplesheet.csv \
        --outdir results
    ```
