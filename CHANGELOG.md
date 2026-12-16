# Changelog

## v3.0

Counts are the same as in v2.7, parameter names and output folders did not change.

**Fixes**
- **`lengths.txt.gz` contained the counts instead of the gene lengths, since it was introduced on 2022-11-18.**
Now contains the average transcript lengths from `tximport`. `counts.txt.gz` was not affected.
- the pipeline now stops with a clear message if a fastq file in the samplesheet does not exist, for both r1 and r2
- the samplesheet validation now detects samples that mix single- and paired-end data
- the message at the end of the run now tells whether the pipeline completed or failed
- use `fastqc --outdir` as fastqc 0.13 does not accept `-o` anymore
- pin versions in `environment.yml`, and use it in the `conda` profile, which had no effect before

**Changes**
- requires Nextflow >= 26.04.0 and follows its strict syntax, older versions do not work anymore
- parameters are declared with types in `main.nf` and validated with the `nf-schema` plugin and `nextflow_schema.json`,
which replaces `schema.nf` and the custom validation code. New `--help` option.
- the samplesheet is validated with `nf-schema` and `assets/schema_samplesheet.json` before the first process starts,
which replaces `validate_samplesheet.R`. `libtype` must now be a valid salmon library type. File paths must not contain spaces.
Sample names must not be plain numbers, because `1.10` and `1.1` could otherwise end up as the same sample,
and must only contain letters, digits and `. _ + -`.
- samples can have fastq files with identical names in different folders, which made MultiQC fail before.
FastQC results are therefore now named by sample, for example `sampleA_R1_fastqc.html`.
- stop at start if a parameter is missing that the chosen mode requires
- software versions are collected with topic channels, are part of the MultiQC report, and are in `pipeline_info/software_versions.yml`
(was `software_versions.txt`)
- the command lines of all tasks are now in the Nextflow report `pipeline_info/execution_report.html` (was `command_lines.txt`)
- resources and publishing moved from the modules to `configs/`
- tests with `nf-test` that check the results and that faulty samplesheets are rejected
- CI commits the software versions, the MultiQC report and the execution report of a test run to `misc/` as example output
- added MIT license
- removed `--min_nf_version`, the minimum version is in the manifest
- the profile `test_with_new_idx` now sets `--only_idx` itself

## v2.7
- last version for Nextflow < 26.04
- summarizes the changes since v2.6.1: container v1.7.3 and fixes for tx2gene
- versions have two digits from now on

## v2.6.1
- go back the the settings from v2.5.2 so expect gentrome index

## v2.6.0
- remove indexing from pipeline, expect pre-made index.
- assume now that partial decoy index or txtome index is used, hence lower memory for quant to 8GB

## v2.5.2
- check in `tximport` process whether there is a mismatch between tx2gene file and quant.sf identifiers
that can be solved by using either of the `ignoreTxVersion` or `ignoreAfterBar` arguments of `tximport()`,
and if so, do it automatically. This is relevant for Ensembl-based annotations where the GTF file often does not contain
transcript versions (like ENSTXXXX.[digit]) but the transcriptome fasta headers do. This then creates a mismatch between
tx2gene and the quant.sf transcript names which is annoying. This check will compensate for it.
- `quant.sf` files from `salmon` are now gzipped

## v2.5.1
- update container

## v2.5
- adapted the idea of the meta-map from nf-core for module inputs
- merge samples with multiple fastq files prior to fastqc/quantification
- robustified reading from samplesheet
- modules that use fastq now read a `[meta, reads]` map that includes the information on
libtype and single-end/paired-end 
- added a trimmer/seqtk module
- all relevant modules now return a tuple with software versions and command lines that
a dedicated process collects and publishes in a summary file at the end of the pipeline
- updated container to v1.6.1
- added CITATIONS.md
- check if files in samplesheet exist

## v2.4
- moved samplesheet validation to a process
- updated container
- report command lines and software versions for salmon and tximport, and emit to publishDir

## v2.3
- use `stageAs` in fastqc and quant modules to deal with situation where several fastq files
per sample have the same name (name collision)

## v2.2a
- add `--skip_tximport` flag

## v2.2
- updated software versions, see `CONTAINERLOG.md`
- added a `schema.version` option to display the current pipeline version

## v2.1
- add native samplesheet validation, checking for existance of the fastq files, that technical replicates have same libtype, no mix of single/paired-end data and that header line of samplesheet is correct

## v2.0
- updated with [nf_blank](https://github.com/ATpoint/nf_blank) template
  - params validation with params listed in `schema.nf`
  - intro message with summary of all params upon startup of pipeline
  - validate minimal NF version
- read fastq files via samplesheet
- detect and automerge technical/lane replicates
- added fastqc and multiqc
- added a CI test for singularity
- add tximport

## phd_project_version
- initial release