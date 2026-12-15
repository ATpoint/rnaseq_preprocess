process FastQC {

    tag "$meta.id"

    input:
    tuple val(meta), path(reads, stageAs: '?/*')

    output:
    path("*.html"), emit: html
    path("*.zip"), emit: zip
    tuple val(task.process), val('fastqc'), eval("fastqc --version | sed 's/^FastQC v//'"), topic: versions

    script:
    """
    fastqc --outdir ./ --quiet $reads
    """

}
