# rnaseq_preprocess

![CI](https://github.com/ATpoint/rnaseq_preprocess/actions/workflows/CI.yml/badge.svg)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A526.04.0-23aa62.svg)](https://www.nextflow.io/)

Nextflow pipeline for RNA-seq: from fastq files to gene-level counts with `salmon` and `tximport`.

![Flowchart](docs/flowchart.svg)

## Usage

Requires Nextflow >= 26.04.0 and one of the profiles `docker`, `singularity`, `podman` or `conda`.

**1. Create the index** (once per genome)

```bash
nextflow run ATpoint/rnaseq_preprocess -r main -profile singularity --only_idx \
    --genome genome.fa.gz --txtome transcripts.fa.gz --gtf annotation.gtf.gz
```

For transcriptomes that are not from GENCODE add `--idx_additional ''`.

**2. Quantify**

```bash
nextflow run ATpoint/rnaseq_preprocess -r main -profile singularity \
    --samplesheet samplesheet.csv --idx path/to/idx --tx2gene path/to/tx2gene.txt
```

The samplesheet has one row per fastq file or pair. Rows with the same sample name are merged, and `r2` is empty for single-end data. `libtype` is the [salmon library type](https://salmon.readthedocs.io/en/latest/library_type.html), with `A` for automatic detection.

```
sample,r1,r2,libtype
sampleA,/path/A_lane1_R1.fq.gz,/path/A_lane1_R2.fq.gz,A
sampleA,/path/A_lane2_R1.fq.gz,/path/A_lane2_R2.fq.gz,A
sampleB,/path/B.fq.gz,,A
```

## Options

| Option | Description |
|---|---|
| `--outdir` | output folder, default `rnaseq_preprocess_results` |
| `--trim_reads --trim_length 75` | trim reads to a fixed length |
| `--quant_additional` | options for `salmon quant`, default `--gcBias --seqBias --posBias` |
| `--only_fastqc` | quality control only |
| `--skip_fastqc`, `--skip_multiqc`, `--skip_tximport` | skip a step |

Use `--help` for all options. Indexing and quantification request 6 CPUs and 30GB of RAM. To change this, or to set up a cluster, provide a [config file](https://docs.seqera.io/nextflow/config) with `-c`.

## Output

| Folder | Content |
|---|---|
| `tximport` | `counts.txt.gz` and `lengths.txt.gz`, genes by samples |
| `salmon_quant` | `salmon` output per sample |
| `multiqc`, `fastqc` | quality control |
| `salmon_idx` | `idx` and `tx2gene.txt`, only with `--only_idx` |
| `pipeline_info` | software versions and the command line of every task |

The counts are `lengthScaledTPM` from `tximport`, so they are already corrected for transcript length. Do not use the lengths as an additional offset.

> [!WARNING]
> Before v2.6.2, `lengths.txt.gz` contained the counts and not the lengths. `counts.txt.gz` was always correct.

See also: [changelog](CHANGELOG.md), [citations](CITATIONS.md)
