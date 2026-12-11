nextflow.enable.types = true

process MC_BIN_DOMAIN {
    tag "${meta.id}:${method}"
    label 'process_medium'

    conda 'bioconda::whokaryote=1.1.2=pyhdfd78af_0'
    container 'quay.io/biocontainers/whokaryote:1.1.2--pyhdfd78af_0'

    input:
    tuple(meta: Map, method: String, bins: Path)
    helper: Path

    stage:
    stageAs bins, 'bins'

    output:
    record(meta: meta, method: method, domain: file("${method}_domain.tsv"),
        euk_bins: file("euk_${method}", type: 'dir'), prok_assignments: file("${method}_prok.tsv"))
    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    mkdir -p "euk_${method}"
    python ${helper} \
        --bins bins \
        --method ${method} \
        --domain "${method}_domain.tsv" \
        --euk-bins "euk_${method}" \
        --prok-assignments "${method}_prok.tsv" \
        --workdir work \
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        whokaryote: '1.1.2'
        domain_rule: 'Whokaryote with 70% base cutoff'
    END_VERSIONS
    """
}
