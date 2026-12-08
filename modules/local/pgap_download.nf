nextflow.enable.types = true

process PGAP_DBDOWNLOAD {
    tag 'PGAP'
    label 'process_single'

    conda "conda-forge::wget=1.25.0"
    container "community.wave.seqera.io/library/wget:1.25.0--817c089a96769e94"

    output:
    record(db: file('pgap_db', type: 'dir'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def version = ProkaryoticAnnotationParams.DEFAULT_PGAP_VERSION
    def input_dir = "pgap_db/input-${version}"
    def data_url = 'https://ncbi-pgap.s3.amazonaws.com/input_data'
    """
    mkdir -p "${input_dir}/uniColl_path"
    wget --tries=3 -O pgap.tgz "${data_url}/input-${version}.tgz"
    tar -xzf pgap.tgz -C pgap_db
    rm pgap.tgz
    test -s "${input_dir}/uniColl_path/taxonomy.sqlite3"

    wget --tries=3 -O taxcheck.tgz "${data_url}/input-${version}.ani.tgz"
    tar -xzf taxcheck.tgz -C pgap_db
    rm taxcheck.tgz
    test -d "${input_dir}/assemblies.cache"
    for ani_file in gencoll.sqlite kmer.sqlite ANI_cutoff.xml kmer_uri_list TaxSynon.tsv GCExtract2.sqlite ani-report.xsl; do
        test -s "${input_dir}/\$ani_file"
    done

    touch "${input_dir}/.pgap_complete" "${input_dir}/.ani_complete"
    printf '%s\\n' '${version}' > pgap_db/VERSION

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pgap: "${version}"
    END_VERSIONS
    """

    stub:
    """
    mkdir -p pgap_db
    printf '${task.process}:\\n    pgap: stub\\n' > versions.yml
    """
}
