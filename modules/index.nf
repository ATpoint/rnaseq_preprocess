process Idx {

    label 'process_idx'

    input:
    path(txtome)
    path(genome)
    val(idxname)
    val(additional)

    output:
    path("decoynames.txt"), emit: decoynames
    path("gentrome.fa.gz"), emit: gentrome
    path(idxname), emit: idx
    tuple val(task.process), val('salmon'), eval("salmon --version | sed 's/^salmon //'"), topic: versions

    script:
    """
    gzip -cd $genome | grep '^>' | cut -d " " -f 1 | sed 's/>//g' > decoynames.txt

    cat $txtome $genome > gentrome.fa.gz

    salmon index --no-version-check -t gentrome.fa.gz -d decoynames.txt -i $idxname -p $task.cpus $additional
    """

}
