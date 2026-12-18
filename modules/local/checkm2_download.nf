nextflow.enable.types = true

process CHECKM2_DBDOWNLOAD {
    tag "CheckM2"

    conda "bioconda::checkm2=1.0.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/checkm2:1.0.1--pyh7cba7a3_0' :
        'community.wave.seqera.io/library/checkm2:1.0.1--034a3a15afae63b1' }"

    output:
    record(db: file('checkm2_db'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    mkdir -p checkm2_db
    echo "Downloading CheckM2 database ..."
    checkm2 database --download --path checkm2_db
    mv checkm2_db/CheckM2_database/uniref100.KO.1.dmnd checkm2_db/uniref100.KO.1.dmnd
    echo "CheckM2 database downloaded successfully"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        checkm2: \$( checkm2 --version )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p checkm2_db
    touch checkm2_db/uniref100.KO.1.dmnd

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        checkm2: '1.0.1'
    END_VERSIONS
    """
}
