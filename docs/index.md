<div align="center">
  <img src="docs/pics/logo_transparent.png" alt="UnlostDx Logo" width="240">
  <h1>UnlostDx: A Genomic Workflow for the Study of Rare Diseases</h1>
  <p><em>Reproducible, HPO-driven clinical variant prioritization for unresolved rare disease cases.</em></p>
</div>

---

## Why UnlostDx?
Clinicians and bioinformaticians investigating rare genetic disorders need transparent, reproducible pipelines that integrate patient phenotypes (**HPO terms**) with genomic sequencing data. **UnlostDx** provides:

* **Zero external container dependencies:** Runs using your own custom-built Apptainer `.sif` images rather than third-party BioContainers.
* **Portable execution:** Switch seamlessly between a **local Linux workstation** and an **HPC Slurm cluster** with a single profile flag.
* **Clinical traceability:** Generates standardized execution reports, timelines, and prioritized candidate variant tables ready for clinical review.

## Quick Run
```bash
nextflow run main.nf \
    -profile apptainer,workstation \
    --sif_dir containers \
    --input samplesheet.csv \
    --genome GRCh38 \
    --outdir results
```
