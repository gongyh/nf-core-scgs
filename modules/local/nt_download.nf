nextflow.enable.types = true

process NT_DBDOWNLOAD {
    tag "NCBI_${db_name}"

    conda "bioconda::blast=2.13.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/blast:2.13.0--hf3cf87c_0' :
        'biocontainers/blast:2.13.0--hf3cf87c_0' }"

    input:
    db_name: String

    output:
    record(db: file("${db_name}_db", type: 'dir'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def db_dir = "${db_name}_db"
    """
    mkdir -p "$db_dir"
    (
        cd "$db_dir"
        update_blastdb.pl --decompress "$db_name"
        blastdbcmd -db "./$db_name" -dbtype nucl -info
    )

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blastn: \$(blastn -version 2>&1 | grep blastn | sed 's/^.*blastn: //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p "${db_name}_db"
    touch "${db_name}_db/${db_name}.nal"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blastn: '2.13.0'
    END_VERSIONS
    """
}
