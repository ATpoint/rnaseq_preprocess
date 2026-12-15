#! /usr/bin/env nextflow

include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'

include { CatFastq } from './modules/cat_fastq'
include { FastQC   } from './modules/fastqc'
include { Idx      } from './modules/index'
include { MultiQC  } from './modules/multiqc'
include { Quant    } from './modules/quant'
include { Trim     } from './modules/trim'
include { Tx2Gene  } from './modules/tx2gene'
include { Tximport } from './modules/tximport'

//------------------------------------------------------------------------
// Parameters, see nextflow_schema.json for the documentation.
// Those without default here get it from nextflow.config, because the
// config itself needs them, for example to publish the results.
//------------------------------------------------------------------------

params {

    help: Boolean = false

    // indexing
    only_idx: Boolean = false
    txtome: String?
    genome: String?
    gtf: String?
    idx_name: String = 'idx'
    idx_additional: String = '--gencode'
    transcript_id: String = 'transcript_id'
    transcript_name: String = 'transcript_name'
    gene_id: String = 'gene_id'
    gene_name: String = 'gene_name'
    gene_type: String = 'gene_type'

    // fastq processing
    samplesheet: String?
    trim_reads: Boolean = false
    trim_length: Integer = 75
    only_fastqc: Boolean = false
    skip_fastqc: Boolean = false
    skip_multiqc: Boolean = false

    // quantification
    idx: String?
    tx2gene: String?
    quant_additional: String = '--gcBias --seqBias --posBias'
    skip_tximport: Boolean = false

    // defaults in nextflow.config
    outdir: String
    publishmode: String
    container: String
    environment: String
    pipe_dir: String
    idx_dir: String
    merge_dir: String
    merge_keep: Boolean
    trim_dir: String
    trim_keep: Boolean
    fastqc_dir: String
    multiqc_dir: String
    quant_dir: String
    tximport_dir: String

}

//------------------------------------------------------------------------
// Helper functions
//------------------------------------------------------------------------

// Stop if a parameter is missing that is required for the chosen mode
def checkRequiredParams(args) {

    def required = ['samplesheet']
    if (args.only_idx) {
        required = ['txtome', 'genome', 'gtf']
    } else if (!args.only_fastqc) {
        required = args.skip_tximport ? ['samplesheet', 'idx'] : ['samplesheet', 'idx', 'tx2gene']
    }

    def missing = required.findAll { name -> !args[name] }
    if (missing) {
        error("Missing required parameter(s): ${missing.collect { name -> "--${name}" }.join(', ')}")
    }

}

// Nextflow turns an empty value on the command line, such as --quant_additional '', into 'true'
def toolOptions(value) {
    return value == 'true' ? '' : value
}

// The samplesheet may contain $baseDir, $projectDir and $launchDir. Stops if the file does not exist.
def resolveFastq(path) {

    def resolved = path.toString()
        .replaceAll(/\$(baseDir|\{baseDir\}|projectDir|\{projectDir\})/, projectDir.toString())
        .replaceAll(/\$(launchDir|\{launchDir\})/, launchDir.toString())

    return file(resolved, checkIfExists: true)

}

// Combine all rows of a sample to [meta, r1, r2], r1 and r2 being lists with one file per technical replicate.
// Checks what a JSON schema cannot express, which is the consistency between the rows of a sample.
def groupSamples(rows) {

    def samples = rows
        .collect { sample, r1, r2, libtype -> [sample: sample.toString(), r1: r1, r2: r2 ?: null, libtype: libtype] }
        .groupBy { row -> row.sample }

    def errors = []
    samples.each { id, reps ->
        def r1 = reps.collect { row -> row.r1 }
        def r2 = reps.findAll { row -> row.r2 }.collect { row -> row.r2 }
        if (reps.collect { row -> row.libtype }.toUnique().size() > 1) {
            errors << "Sample ${id} has multiple different libtypes"
        }
        if (r2 && r2.size() != r1.size()) {
            errors << "Sample ${id} has a mix of single-end and paired-end files"
        }
        if ((r1 + r2).toUnique().size() != (r1 + r2).size()) {
            errors << "Sample ${id} has duplicated fastq files"
        }
    }
    if (errors) {
        error("Validation of the samplesheet failed:\n- ${errors.join('\n- ')}")
    }

    return samples.collect { id, reps ->
        def r1 = reps.collect { row -> resolveFastq(row.r1) }
        def r2 = reps.findAll { row -> row.r2 }.collect { row -> resolveFastq(row.r2) }
        [[id: id, lib_type: reps[0].libtype, single_end: r2.isEmpty()], r1, r2]
    }

}

//------------------------------------------------------------------------
// Workflow
//------------------------------------------------------------------------

workflow {

    main:

    if (params.help) {
        log.info(paramsHelp())
        exit(0)
    }

    validateParameters()
    checkRequiredParams(params)
    log.info(paramsSummaryLog())

    ch_multiqc          = channel.empty()
    ch_multiqc_versions = channel.empty()

    if (params.only_idx) {

        Idx(file(params.txtome), file(params.genome), params.idx_name, toolOptions(params.idx_additional))

        Tx2Gene(
            file(params.gtf),
            [params.transcript_id, params.transcript_name, params.gene_id, params.gene_name, params.gene_type]
        )

    } else {

        // Samples with more than one fastq file per read are merged first
        ch_samples = channel
            .fromList(groupSamples(samplesheetToList(params.samplesheet, "${projectDir}/assets/schema_samplesheet.json")))
            .branch { _meta, r1, _r2 ->
                merge: r1.size() > 1
                single: true
            }

        CatFastq(ch_samples.merge)

        // From here on it is always [meta, reads]
        ch_fastq = ch_samples.single
            .map { meta, r1, r2 -> [meta, r1 + r2] }
            .mix(CatFastq.out.fastq)

        if (!params.skip_fastqc) {
            FastQC(ch_fastq)
            ch_multiqc = ch_multiqc.mix(FastQC.out.zip)
        }

        if (!params.only_fastqc) {

            if (params.trim_reads) {
                Trim(ch_fastq, params.trim_length, params.trim_keep)
                ch_fastq = Trim.out.fastq
            }

            Quant(ch_fastq, file(params.idx), toolOptions(params.quant_additional))
            ch_multiqc = ch_multiqc.mix(Quant.out.quant)

            if (!params.skip_tximport) {
                Tximport(Quant.out.quant.collect(), file(params.tx2gene))
            }

        }

    }

    // Every process sends its software versions to the topic 'versions'. Here they are formatted as YAML.
    ch_versions = channel.topic('versions')
        .map { process, tool, version -> [process.tokenize(':').last(), "  ${tool}: '${version}'"] }
        .unique()
        .groupTuple()
        .map { process, tools -> "${process}:\n${tools.sort().join('\n')}" }
        .mix(channel.of("Workflow:\n  Nextflow: '${workflow.nextflow.version}'\n  rnaseq_preprocess: '${workflow.manifest.version}'"))

    if (!params.only_idx && !params.skip_multiqc) {

        // MultiQC recognises the versions by the file name
        ch_versions_file = ch_versions.collectFile(name: 'software_mqc_versions.yml', newLine: true, sort: true)

        // MultiQC must not write into the topic as it waits for the topic to be complete
        MultiQC(ch_multiqc.mix(ch_versions_file).collect())
        ch_multiqc_versions = MultiQC.out.version.map { version -> "MultiQC:\n  multiqc: '${version}'" }

    }

    ch_versions
        .mix(ch_multiqc_versions)
        .collectFile(name: 'software_versions.yml', storeDir: params.pipe_dir, newLine: true, sort: true)

    onComplete:

    if (workflow.success) {
        log.info("Pipeline completed! Results are in: ${params.outdir}")
    } else {
        log.error("Pipeline FAILED! See the error message above and .nextflow.log")
    }

}
