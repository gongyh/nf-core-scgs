nextflow.enable.types = true

process TAXBIN_ASSIGN {
    tag "${meta.id}"
    label 'process_low'

    conda 'conda-forge::python=3.10'
    container 'scgs/mulled-v2-28c5d03d1ac8475499ba2a43715feecc3e991223:c795f73b9d282e25900663d2b634c26711c5b8a4-0'

    input:
    tuple(meta: Map, assembly: Path, taxonomy: Path, gff: List<Path>, kos: List<Path>)
    prok_rank: String
    euk_rank: String

    output:
    record(meta: meta, bins: file('bins', type: 'dir'), manifest: file("${meta.id}.bins.tsv"), assignments: file("${meta.id}.bin.csv"))

    script:
    def gene_option = gff ? "--gff ${MultiqcTable.quote(gff[0].name)}" : ''
    def ko_option = kos ? "--kos ${MultiqcTable.quote(kos[0].name)}" : ''
    """
    taxbin.py assign --sample ${MultiqcTable.quote(meta.id.toString())} \\
        --assembly ${MultiqcTable.quote(assembly.name)} --taxonomy ${MultiqcTable.quote(taxonomy.name)} \\
        --prok-rank ${MultiqcTable.quote(prok_rank)} --euk-rank ${MultiqcTable.quote(euk_rank)} \\
        ${gene_option} ${ko_option}
    """
}
