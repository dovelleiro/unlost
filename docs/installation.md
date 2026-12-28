# Installation

## 1. Prerequisites
Ensure the following tools are installed on your workstation or cluster:

* [Nextflow](https://nextflow.io) (`>=24.04.0`)
* [Apptainer](https://apptainer.org) (`>=1.2.0`)

## 2. Build the Apptainer Container
**UnlostDx** uses a self-contained Apptainer definition file (`containers/unlostdx_core.def`) so you have complete control over tool versions.

```bash
git clone https://github.com
cd unlostdx

# Build the local .sif image
apptainer build containers/unlostdx_core.sif containers/unlostdx_core.def
```
