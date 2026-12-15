# rnaseq_preprocess

![CI](https://github.com/ATpoint/rnaseq_preprocess/actions/workflows/CI.yml/badge.svg)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A526.04.0-23aa62.svg?labelColor=000000)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000&logo=data%3Aimage%2Fjpeg%3Bbase64%2C%2F9j%2F4AAQSkZJRgABAQAAkACQAAD%2F2wBDABwcHBwcHDAcHDBEMDAwRFxEREREXHRcXFxcXHSMdHR0dHR0jIyMjIyMjIyoqKioqKjExMTExNzc3Nzc3Nzc3Nz%2F2wBDASIkJDg0OGA0NGDmnICc5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ubm5ub%2FwAARCACAAHgDASIAAhEBAxEB%2F8QAGgAAAgMBAQAAAAAAAAAAAAAABAUAAgMBBv%2FEADMQAAIBAwIDBgYBAwUAAAAAAAECAAMEESExEpHRBRVBUVJxEyIyYYGxQhQzwUNTgpLh%2F8QAGAEAAwEBAAAAAAAAAAAAAAAAAAIDAQT%2FxAAfEQEBAQACAgMBAQAAAAAAAAAAAQIDESExEkFRIjL%2F2gAMAwEAAhEDEQA%2FADe5rX1PzHSTua19T8x0jYbTsAUdzWvqfmOknc1r6n5jpG8yq1kpDLn8eMAW9zWvqfmOko3ZNmmrOw9yOk0qXdR9F%2BUfbeCHU5OspOP9SvJ%2BIbHs4f6jn2x0lk7OsnVmDVMLvt0lYZb%2FANqr7CG8yS0Z3bQw7OsD%2FNx746TVeybNvpdz%2BR0kk%2B4nLOSn7W7mtfU%2FMdJO5rX1PzHSbJcOujfMIalRagyplM6lb2WdzWvqfmOknc1r6n5jpG8kZpR3Na%2Bp%2BY6SRvJAODadnBtMq9UUU4vHwEILelLi4FEYGrGKWZnPExyTOMxYlmOSZtRoNWbTQDcy8kzHPbdVkqM54UGTDqdid6h%2FA6w6nTSmvCgxLxLu%2FSk459h1taA%2Fjn31mop01BCqADvLznEvmIndp%2BoyNCkf449pg9r4ofwYZkHYzsS4lHRQyspwwwZFYqeJTgxo6K4wwzF1Wk1I66jwMjrHXllg2jWFQYOjTeJwSpBG4jOlUFRc%2BPjKY334rZWskkko1wbRPc1fi1DjYaCMq7%2FDolhvsPzEsrxz7S5L9NKdM1XCL4x0iLTUIuwgtlT4U%2BId2%2FUNi7vd6bjPU7Ud0poXc4UakmILjtaq5K244F8zqeXhO9r1yai242UcR9ztEsMw9rZ69aocu7H8n%2FGJjgeIEk0p06lVxTpqWY%2BAjMZj5dV09tP1N0ubin9FRh%2Bc%2FvM2fs%2B8QZamSPsQYHAHFn2jd1KyUWw%2FEcZIwceJ0noGUOpVtjEHY9HiqPXP8Rwj3OpnoZPTYUuhRipl6L8DjyOhhNymU4xuP1AJzWfGsOZJlRbjpgyS8vZgt63yIvmcxbvp5w69yXT2MFpqTUUHzE6M%2BnPvzo7VQqhR4CWkkkHQ8l2ln%2BtqZ%2B2PbEBjzti3IIul20Vv8RJKy%2BC1yF2d0bSr8Th4gRgjx%2FEEkgHsaF7bXGlNhnyOh5TC9sEuV40wKg2Pn9jPKw%2B37QuaGnFxr5N13i%2FH8b29BYUDb2qIww27e5hkGtbqndoXp5GDgg%2BBhMStcYcSlT4xRtpHEU1Bh2H3MlyRlF2p0ZfIySlr9Te0kbHoRtVdkxjxEzFZiQDiXrj5QfKCx2mckqp4lB85aAUcIylKgBDaYPjEdz2QQS1qdPS3%2BDL9sViPh0VODniOPttNLPtRKgFO5PC%2B3F4HoY079sIKlKpRbhqqUP36zOe3dadVOFwGU%2BeonjrhaaV6iUjlAcCNL2yxjJJJGAuzuGt7hXB0JCsPsek9hPCHY4nuV%2Bke0TTYtF7XNQMQMYz5Q52CqWPgIonNy6666V4537H29V6hIbGkk5aD5S3mZI%2BP8%2BS79%2BBDrxIRF8ZDaB1k4WyNjHK1oNkcB8IRFqsVIYeEPVhUXIgHkr6r8a6dxsDwj2H%2FALmCR1V7GqDWjUDfZtDzHSBP2fepvTJ9iDKSwoMEgcIJA8gTicmzW9wv1UnH%2FEyvwq3%2B2%2F8A1MYM5IStpdP9NJvyMfuH0eyKznNdgg8hqekzsA7G3NzcKP4qQzH22H5nr5jRoUrdPh0hgfv3l6jimvEZPWvs0ga6fAFMeOpgMszF2LNuZtb0%2BN8nZZyW%2FLTon8wdSTgphZJpJOmTrw564NpV1Drgyw2nZoLmUqcGdRyhyIZUphxrv5wJlKHDQA5KiuNOUvFoJGomy12H1awAySYCuh3yJf4qFS2dBvANJIMbqmNsmYPdO2i%2FL%2B4l5Mw8xaMqVVpjXfyi2pUao2W5ShJJydZZEZzwqJDW7rwrnMy4ql2CruY1poKahRK0qS0h5k7may3HjrzUt67SSSSUI4Np2J%2B%2Bbb0vyHWd75tvS%2FIdYA3lWUMMMMxV3zbel%2BQ6yd823pfkOsAMegRqmswKlfqGJl3zbel%2BQ6znfNqf4PyHWAazVf7VT2gR7VsjvTbkOsnetngrwPg77dZlnhsWnVVm%2BkZmY7TsRtTbkOs075tRsj8h1kZw%2FtVvJ%2BCUtWOtQ4%2BwhqoqDCjAirvm29L8h1k75tvS%2FIdZXOJPSd1abyRR3zbel%2BQ6yd823pfkOsYpvJE%2FfNt6X5DrJAP%2F2Q%3D%3D)](https://sylabs.io/docs/)  

## Introduction

**rnaseq_preprocess** is a Nextflow pipeline for RNA-seq quantification with `salmon`. The steps are:

1. merge technical replicates, if a sample has more than one fastq file (pair)
2. quality control with `fastqc`
3. optional trimming to a fixed length with `seqtk`
4. quantification with `salmon`
5. summary to the gene level with `tximport`
6. summary report with `MultiQC`

It requires Nextflow >= 26.04.0 and either Docker, Singularity, Podman or conda.

## Usage

**1. Create the index**

This creates an index with the genome as decoy, and the map of transcripts to genes. It must be run first and separately.

```bash
nextflow run ATpoint/rnaseq_preprocess -r main -profile singularity,slurm --only_idx \
    --genome path/to/genome.fa.gz --txtome path/to/txtome.fa.gz --gtf path/to/foo.gtf.gz
```

The default `--idx_additional '--gencode'` is for GENCODE transcriptomes.

**2. Quantify**

```bash
nextflow run ATpoint/rnaseq_preprocess -r main -profile singularity,slurm \
    --idx path/to/idx/ --tx2gene path/to/tx2gene.txt --samplesheet path/to/samplesheet.csv
```

**Samplesheet**

```
sample,r1,r2,libtype
sampleA,/path/to/A_lane1_1.fq.gz,/path/to/A_lane1_2.fq.gz,A
sampleA,/path/to/A_lane2_1.fq.gz,/path/to/A_lane2_2.fq.gz,A
sampleB,/path/to/B.fq.gz,,A
```

- `sample`: name of the sample. Rows with the same name are technical replicates and are merged. Must not be a plain number.
- `r1`, `r2`: paths to the fastq files, `r2` is empty for single-end data. Can contain `$launchDir` and `$projectDir`.
- `libtype`: [library type](https://salmon.readthedocs.io/en/latest/library_type.html) of `salmon`, `A` is automatic detection

The pipeline stops before the first process if a file does not exist, or if the rows of a sample differ in library type or in single-end/paired-end.

## Parameters

`nextflow run ATpoint/rnaseq_preprocess -r main --help` lists all parameters. They are documented in [nextflow_schema.json](nextflow_schema.json). The most relevant are:

| Parameter | Description | Default |
|---|---|---|
| `--outdir` | folder for the results | `rnaseq_preprocess_results` |
| `--quant_additional` | additional options for `salmon quant`, `--gcBias` is removed for single-end samples | `--gcBias --seqBias --posBias` |
| `--trim_reads`, `--trim_length` | trim reads to a fixed length | `false`, `75` |
| `--merge_keep`, `--trim_keep` | keep merged or trimmed fastq files | `false` |
| `--only_fastqc` | stop after `fastqc` | `false` |
| `--skip_fastqc`, `--skip_multiqc`, `--skip_tximport` | skip a step | `false` |

Every step has a parameter for its output folder, such as `--quant_dir`. This is a full path and not relative to `--outdir`.

Indexing and quantification use 6 CPUs and 30GB of RAM, see [configs/resources.config](configs/resources.config). The profile `slurm` is an example that uses a queue `normal` for up to 8h, see [configs/schedulers.config](configs/schedulers.config). Both can be changed with an own config file and `-c`.

## Output

| Folder | Content |
|---|---|
| `salmon_idx` | index and `tx2gene.txt` (only with `--only_idx`) |
| `fastqc`, `multiqc` | quality control, the MultiQC report includes the software versions |
| `salmon_quant` | results of `salmon` per sample |
| `tximport` | `counts.txt.gz` and `lengths.txt.gz`, see below |
| `pipeline_info` | `software_versions.yml`, and `execution_report.html` with runtime, resources and command line of every task |

`counts.txt.gz` are gene-level counts from `tximport` with `countsFromAbundance="lengthScaledTPM"`. They are already corrected for differences in transcript length between samples, so do not use `lengths.txt.gz` as an additional offset. `lengths.txt.gz` are the average transcript lengths per gene and sample.

> **Note:** Before v2.6.2, `lengths.txt.gz` contained the counts instead of the lengths.

## Development

The tests use [nf-test](https://www.nf-test.com) and the small dataset in [test](test/):

```bash
nf-test test --profile +docker
```

Citations are in [CITATIONS.md](CITATIONS.md), changes in [CHANGELOG.md](CHANGELOG.md) and [CONTAINERLOG.md](CONTAINERLOG.md).
