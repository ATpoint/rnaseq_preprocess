process Quant {

    tag "$meta.id"

    label 'process_quant'

    input:
    tuple val(meta), path(reads)
    path(idx)
    val(additional)

    output:
    path("$meta.id"), emit: quant
    tuple val(task.process), val('salmon'), eval("salmon --version | sed 's/^salmon //'"), topic: versions

    script:
    // --gcBias is only for paired-end data
    def args = meta.single_end ? additional.replaceAll('--gcBias', '') : additional
    def use_reads = meta.single_end ? "-r $reads" : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    salmon quant --no-version-check --validateMappings -i $idx -o $meta.id -l $meta.lib_type -p $task.cpus $args $use_reads
    gzip --best ${meta.id}/quant.sf
    """

}
