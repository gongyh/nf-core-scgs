nextflow.enable.types = true

process MDMCLEANER_DBDOWNLOAD {
    tag 'Zenodo 5698995'
    label 'process_single'

    conda 'conda-forge::python=3.12'
    container 'docker.io/library/python:3.12.12-slim'

    output:
    record(db: file('mdmcleaner_db', type: 'dir'))

    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    python3 - <<'PY'
    import hashlib
    import tarfile
    from pathlib import Path
    from urllib.request import urlopen

    # The publication archive and checksum are pinned by MDMcleaner 0.8.7.
    url = 'https://zenodo.org/records/5698995/files/MDMcleanerDB.tar.bz2'
    expected_md5 = 'b3862577d25000805cc5830f0b1d50e3'
    archive = Path('MDMcleanerDB.tar.bz2')
    digest = hashlib.md5()
    with urlopen(url, timeout=120) as response, archive.open('wb') as output:
        while block := response.read(1024 * 1024):
            output.write(block)
            digest.update(block)
    if digest.hexdigest() != expected_md5:
        raise SystemExit('MDMcleaner database archive failed its MD5 checksum')

    db = Path('mdmcleaner_db')
    db.mkdir()
    with tarfile.open(archive, 'r|bz2') as bundle:
        bundle.extractall(db, filter='data')

    for filename in (
        'progress_step08a.json',
        'DB_versions.txt',
        'gtdb_all.accession2taxid.sorted',
        'gtdb_taxonomy_br.json.gz',
        'gtdb_lcawalkdb_br.db',
        'gtdbplus_protdb.dmnd',
    ):
        required = db / 'gtdb' / filename
        if not required.is_file() or required.stat().st_size == 0:
            raise SystemExit(f'MDMcleaner database file missing or empty: {required}')
    archive.unlink()
    PY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mdmcleaner_database: 'zenodo.5698995'
    END_VERSIONS
    """

    stub:
    """
    mkdir -p mdmcleaner_db/gtdb

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mdmcleaner_database: 'zenodo.5698995'
    END_VERSIONS
    """
}
