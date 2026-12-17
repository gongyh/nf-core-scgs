nextflow.enable.types = true

process EUKCC {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::eukcc=2.1.0=pypyhdfd78af_0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eukcc:2.1.0--pypyhdfd78af_0' :
        'biocontainers/eukcc:2.1.0--pypyhdfd78af_0' }"

    input:
    tuple(meta: Map, contig: Path)
    db: Path

    output:
    record(meta: meta, out_put: file("*", type: "dir"), mqc: file('scgs_eukcc_mqc.tsv'))
    topic:
    file("versions.yml") >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat $contig | sed 's/_length.*\$//g' > ${prefix}_clean.fasta
    eukcc single --out $prefix --db $db --threads ${task.cpus} ${prefix}_clean.fasta || echo "Ignore minor errors of eukcc!"
    mkdir -p "${prefix}"

    ${MultiqcTable.header('scgs_eukcc', 'EukCC Genome Quality', 'Sample\tCompleteness (%)\tContamination (%)')}
    if [ -f "${prefix}/eukcc.tsv" ]; then
        awk -F '\\t' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} 'NR > 1 && \$2 != "" && \$3 != "" {
            print sample "\\t" \$2 "\\t" \$3
        }' "${prefix}/eukcc.tsv" >> scgs_eukcc_mqc.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukcc: \$(echo \$(eukcc -v 2>&1) | sed 's/^.*EukCC version //; s/Using.*\$//')
    END_VERSIONS
    """
}
