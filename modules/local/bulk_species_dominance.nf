nextflow.enable.types = true

process BULK_SPECIES_DOMINANCE {
    label 'process_single'
    cpus 1
    memory 2.GB
    time 1.h

    conda 'conda-forge::python=3.11.5'
    container 'docker.io/library/python:3.11.5-slim'

    input:
    bulk_abundance: Path
    gtdb_results: Path
    top_n: Integer
    min_abundance_pct: Float

    stage:
    stageAs bulk_abundance, 'bulk_merged.tsv'
    stageAs gtdb_results, 'gtdb_results'

    output:
    record(by_bulk: file('species_by_bulk.tsv'), summary: file('species_summary.tsv'), mqc: file('scgs_bulk_dominance_mqc.tsv'))

    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    bulk_species_dominance.py \\
        --bulk-abundance ${bulk_abundance} \\
        --gtdb-results ${gtdb_results} \\
        --top-n ${top_n} \\
        --min-abundance-pct ${min_abundance_pct}

    {
        printf '%s\\n' '# id: scgs_bulk_dominance' '# section_name: Bulk Species Dominance' '# plot_type: table' \\
            '# pconfig:' '#   id: scgs_bulk_dominance_table' '#   col1_header: Species'
        cat species_summary.tsv
    } > scgs_bulk_dominance_mqc.tsv

    printf '${task.process}:\\n  python: %s\\n' "\$(python3 --version | cut -d ' ' -f2)" > versions.yml
    """
}
