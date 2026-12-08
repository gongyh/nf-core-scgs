nextflow.enable.types = true

def shellQuote(value: String) {
    return "'" + value.replace("'", "'\"'\"'") + "'"
}

process PGAP {
    tag "$meta.id"
    label 'process_medium'
    container "docker.io/ncbi/pgap:${ProkaryoticAnnotationParams.DEFAULT_PGAP_VERSION}"

    input:
    tuple(meta: Map, fasta: Path, organism: String)
    data_dir: Path
    version: String

    stage:
    stageAs fasta, '.pgap_inputs/assembly.fasta'
    stageAs data_dir, '.pgap_inputs/data'

    output:
    record(meta: meta, annotation_dir: file("${meta.id}", type: 'dir', optional: true),
        faa: file("${meta.id}/annot.faa", optional: true), gbk: file("${meta.id}/annot.gbk", optional: true),
        fallback_fasta: file('pgap_fallback.fna', optional: true), mqc: file('scgs_annotation_mqc.tsv', optional: true))
    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    pgap_cwl.py .pgap_inputs/assembly.fasta .pgap_inputs/data ${shellQuote(organism)} ${shellQuote(meta.id.toString())}

    ${MultiqcTable.genbank("${meta.id}/annot.gbk", meta.id.toString(), "pgap")}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pgap: ${version}
    END_VERSIONS
    """
}
