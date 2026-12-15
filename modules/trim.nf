process Trim {

    tag "$meta.id"

    input:
    tuple val(meta), path(reads, stageAs: '?/*')
    val(length)
    val(keep)

    output:
    tuple val(meta), path("*_trimmed.fq.gz"), emit: fastq
    tuple val(task.process), val('seqtk'), eval("seqtk 2>&1 | sed -n 's/^Version: //p' || true"), topic: versions

    script:
    // A single file is not a list, and reads[0] would be the first folder of its path
    def (r1, r2) = reads instanceof List ? reads : [reads, null]
    // Temporary files only need fast compression
    def level = keep ? '-6' : '--fast'
    def trim_r2 = meta.single_end ? '' : "seqtk trimfq -L $length $r2 | gzip $level > ${meta.id}_R2_trimmed.fq.gz"
    """
    seqtk trimfq -L $length $r1 | gzip $level > ${meta.id}_R1_trimmed.fq.gz
    $trim_r2
    """

}
