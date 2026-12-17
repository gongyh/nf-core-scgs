nextflow.enable.types = true

process STARAMR {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda:staramr=0.8.0=pyhdfd78af_0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/staramr:0.8.0--pyhdfd78af_0' :
        'biocontainers/staramr:0.8.0--pyhdfd78af_0' }"

    input:
    tuple(meta: Map, contigs: Path, acquired: Boolean, point: Boolean, species: String)

    output:
    record(meta: meta, out_put: file("${task.ext.prefix ?: meta.id}", type: "dir"), mqc: file('scgs_staramr_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def point_args = acquired && !point ? '' : "--pointfinder-organism $species"
    """
    staramr search $point_args -o $prefix $contigs

    ${MultiqcTable.header('scgs_staramr', 'StarAMR Results', 'Sample\tAcquired resistance hits\tResistance mutations\tPlasmid replicon hits')}
    if [ -f "${prefix}/resfinder.tsv" ] || [ -f "${prefix}/pointfinder.tsv" ] || [ -f "${prefix}/plasmidfinder.tsv" ]; then
        printf '%s' ${MultiqcTable.rowLabel(meta.id.toString())} >> scgs_staramr_mqc.tsv
        for tool in resfinder pointfinder plasmidfinder; do
            if [ -f "${prefix}/\$tool.tsv" ]; then
                printf '\\t%s' "\$(awk 'NR > 1 && NF { count++ } END { print count+0 }' "${prefix}/\$tool.tsv")"
            else
                printf '\\t'
            fi
        done >> scgs_staramr_mqc.tsv
        printf '\\n' >> scgs_staramr_mqc.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        staramr: \$(echo \$(staramr -V 2>&1) | sed 's/^.*staramr //; s/Using.*\$//')
    END_VERSIONS
    """
}
