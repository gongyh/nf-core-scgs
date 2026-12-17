nextflow.enable.types = true

process ACDC {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::acdc=1.02=h4ac6f70_0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/acdc:1.02--h4ac6f70_0' :
        'biocontainers/acdc:1.02--h4ac6f70_0' }"

    input:
    tuple(meta: Map, contigs: Path)
    tuple(_tax_meta: Object, tax: Path)
    db: Path

    output:
    record(meta: meta, out_put: file("*", type: "dir"), mqc: file('scgs_acdc_mqc.tsv'))
    topic:
    file("versions.yml") >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat $tax | grep -v '^#' | cut -f1,18 > genus.txt
    /usr/local/bin/acdc -i $contigs -m 1000 -b 100 -o $prefix -K $db -x genus.txt -T ${task.cpus}

    ${MultiqcTable.header('scgs_acdc', 'ACDC Contamination Screening', 'Sample\tContamination state\tConnected components confidence\tDip test confidence')}
    for result in "${prefix}"/*.yaml; do
        [ -f "\$result" ] || continue
        awk -F ': ' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '
            /^contamination_state: / { state = \$2 }
            /^confidence_cc: / { cc = \$2 }
            /^confidence_dip: / { dip = \$2 }
            END {
                if (state != "" || cc != "" || dip != "") {
                    printf "%s\\t%s\\t%s\\t%s\\n", sample, state, cc, dip
                }
            }
        ' "\$result" >> scgs_acdc_mqc.tsv
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        acdc: '1.02'
    END_VERSIONS
    """
}
