<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="pics/logo_black.jpg">
    <source media="(prefers-color-scheme: light)" srcset="pics/logo_transparent.png">
    <img alt="UnlostDx Logo" src="pics/logo_transparent.png" width="190">
  </picture>
  <h1>UnlostDx: A Genomic Workflow for the Study of Rare Diseases</h1>
  <p>
    <a href="https://nextflow.io"><img src="https://shields.io" alt="Nextflow"></a>
    <a href="https://opensource.org"><img src="https://shields.io" alt="License: MIT"></a>
  </p>
</div>

## Overview
**UnlostDx** is a reproducible Nextflow DSL2 bioinformatics pipeline designed to prioritize candidate variants and assist clinicians in diagnosing unresolved rare disease cases.

## Quick Start

1. Install [Nextflow](https://nextflow.io) (`>=24.04.0`) and either [Docker](https://docker.com) or [Singularity](https://sylabs.io).
2. Run the pipeline on a test samplesheet:

```bash
nextflow run your-org/unlostdx \
    -profile docker \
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
