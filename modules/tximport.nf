process Tximport {

    label 'process_tximport'

    input:
    path(quants)
    path(tx2gene)

    output:
    path("counts.txt.gz"), emit: counts
    path("lengths.txt.gz"), emit: lengths
    tuple val(task.process), val('r-base'), eval("Rscript -e 'cat(as.character(getRversion()))'"), topic: versions
    tuple val(task.process), val('tximport'), eval("Rscript -e 'cat(as.character(packageVersion(\"tximport\")))'"), topic: versions

    script:
    def quant_dirs = quants instanceof List ? quants.join(',') : quants
    """
    Rscript --vanilla ${projectDir}/bin/tximport.R $quant_dirs $tx2gene
    """

}
