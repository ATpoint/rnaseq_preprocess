process Tx2Gene {

    label 'process_tx2gene'

    input:
    path(gtf)
    val(columns) // names of the GTF columns: transcript_id, transcript_name, gene_id, gene_name, gene_type

    output:
    path("tx2gene.txt"), emit: tx2gene
    tuple val(task.process), val('r-base'), eval("Rscript -e 'cat(as.character(getRversion()))'"), topic: versions
    tuple val(task.process), val('rtracklayer'), eval("Rscript -e 'cat(as.character(packageVersion(\"rtracklayer\")))'"), topic: versions

    script:
    """
    Rscript --vanilla ${projectDir}/bin/tx2gene.R $gtf tx2gene.txt ${columns.join(' ')}
    """

}
