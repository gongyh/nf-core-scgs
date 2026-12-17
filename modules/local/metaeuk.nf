nextflow.enable.types = true

process METAEUK {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::metaeuk=7.bba0d80"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/metaeuk:7.bba0d80--pl5321hd6d6fdc_2' :
        'quay.io/biocontainers/metaeuk:7.bba0d80--pl5321hd6d6fdc_2' }"

    input:
    tuple(meta: Map, contigs: Path)
    database: Path

    output:
    record(meta: meta, faa: file("${prefix}.fas"), out_put: files("${prefix}*"), mqc: file('scgs_metaeuk_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    database_path = database.name
    """
    # MetaEuk accepts a protein FASTA or an MMseqs2-formatted protein database.
    # When a database directory is staged, resolve its database basename.
    metaeuk_db="${database_path}"
    if [ -d "${database_path}" ]; then
        db_base=\$(find "${database_path}" -maxdepth 1 -name '*.version' -printf '%f\\n' | sed 's/\\.version\$//' | head -n 1)
        if [ -n "\$db_base" ]; then
            metaeuk_db="${database_path}/\$db_base"
        fi
    fi

    cat $contigs | sed 's/_length.*\$//g' > ${prefix}_clean.fasta
    mkdir -p tmp
    metaeuk easy-predict --threads ${task.cpus} ${prefix}_clean.fasta \"\$metaeuk_db\" ${prefix} tmp

    # Keep the expected files present for assemblies without a prediction.
    touch ${prefix}.fas ${prefix}.codon.fas ${prefix}.headersMap.tsv ${prefix}.gff

    ${MultiqcTable.header('scgs_metaeuk', 'MetaEuk Gene Prediction', 'Sample\\tPredicted protein sequences')}
    awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '/^>/ { proteins++ }
        END { printf "%s\\t%d\\n", sample, proteins + 0 }' "${prefix}.fas" >> scgs_metaeuk_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        metaeuk: \$(metaeuk 2>&1 | sed -n 's/^metaeuk Version: //p' | head -n 1)
    END_VERSIONS
    """
}
