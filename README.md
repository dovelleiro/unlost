<div align="center">
  <a href="https://dovelleiro.github.io/unlost/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="pics/logo_black.jpg">
      <source media="(prefers-color-scheme: light)" srcset="pics/logo_transparent.png">
      <img alt="UnlostDx Logo" src="pics/logo_transparent.png" width="190">
    </picture>
  </a>
  <p>
    <strong>Documentation:</strong> <a href="https://dovelleiro.github.io/unlost/">https://dovelleiro.github.io/unlost/</a>
  </p>
  <h1>UnlostDx: A Genomic Workflow for the Study of Rare Diseases</h1>
  <p>
    <a href="https://nextflow.io"><img src="https://shields.io" alt="Nextflow"></a>
    <a href="https://apptainer.org"><img src="https://shields.io" alt="Apptainer"></a>
    <a href="https://opensource.org"><img src="https://shields.io" alt="License: MIT"></a>
  </p>
</div>

## Overview
**UnlostDx** is a reproducible Nextflow DSL2 bioinformatics pipeline designed to prioritize candidate variants and assist clinicians in diagnosing unresolved rare disease cases. It runs seamlessly on both local Linux workstations and Slurm HPC clusters using custom-built Apptainer `.sif` images.

## Quick Start

1. **Install dependencies:** Ensure [Nextflow](https://nextflow.io) (`>=24.04.0`) and [Apptainer](https://apptainer.org) are installed on your system.
2. **Build the Apptainer container** from the included definition file:

```bash
apptainer build containers/unlostdx_core.sif containers/unlostdx_core.def
```

3. **Run the pipeline:**

* **On a local workstation:**
```bash
nextflow run dovelleiro/unlost \
    -profile apptainer,workstation \
    --sif_dir containers \
    --input samplesheet.csv \
    --genome GRCh38 \
    --outdir results
```

* **On a Slurm HPC cluster:**
```bash
nextflow run dovelleiro/unlost \
    -profile apptainer,slurm \
    --sif_dir /shared/cluster/path/containers \
    --input samplesheet.csv \
    --genome GRCh38 \
    --outdir results
```

## Input Samplesheet (`samplesheet.csv`)
```csv
sample,fastq_1,fastq_2,phenotype_hpo
PROBAND_01,/path/to/proband_R1.fastq.gz,/path/to/proband_R2.fastq.gz,HP:0001250;HP:0001263
```

## Citation
If you use **UnlostDx** in your clinical research, please cite this repository.
