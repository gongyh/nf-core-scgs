nextflow.enable.types = true

process FCSGX_DBDOWNLOAD {
    tag 'NCBI all'
    label 'process_single'

    conda 'bioconda::ncbi-fcs-gx=0.5.5=h9948957_0'
    container 'quay.io/biocontainers/ncbi-fcs-gx:0.5.5--h9948957_0'

    output:
    record(db: file('fcs_gx_db', type: 'dir'))

    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    mkdir -p fcs_gx_db
    sync_files.py get \\
        --mft https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest \\
        --dir fcs_gx_db
    if [[ ! -s fcs_gx_db/all.gxi || ! -s fcs_gx_db/all.manifest ]]; then
        echo 'FCS-GX download did not produce all.gxi and all.manifest' >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fcsgx: '0.5.5'
    END_VERSIONS
    """

    stub:
    """
    mkdir -p fcs_gx_db
    touch fcs_gx_db/all.gxi fcs_gx_db/all.manifest

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fcsgx: '0.5.5'
    END_VERSIONS
    """
}
