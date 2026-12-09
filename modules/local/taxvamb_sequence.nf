nextflow.enable.types = true

process TAXVAMB_SEQUENCE {
    tag "${meta.id}"
    label 'process_high'
    label 'process_gpu'

    conda "${moduleDir}/vamb_env.yaml"
    container 'community.wave.seqera.io/library/python_pip_vamb_torch_torchvision:544a46b38fe75bc6'

    input:
    tuple(meta: Map, assembly: Path, taxonomy: Path)

    output:
    record(meta: meta, results: file("${meta.id}", type: 'dir'), mqc_tsv: file("${meta.id}/${meta.id}_taxvamb_mqc.tsv"))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def cuda = task.accelerator ? '--cuda' : ''
    def args = task.ext.args ?: ''
    def prefix = MultiqcTable.quote(meta.id.toString())
    """
    taxvamb_sequence.py --fasta ${MultiqcTable.quote(assembly.name)} \\
        --taxonomy ${MultiqcTable.quote(taxonomy.name)} --outdir ${prefix} \\
        --threads ${task.cpus} ${cuda} ${args}

    if [ -f ${prefix}/vaevae_clusters_unsplit.tsv ]; then
        awk -F '\\t' 'NR > 1 { print \$2 "\\t" \$1 }' ${prefix}/vaevae_clusters_unsplit.tsv > ${prefix}/scaffolds2bin.tsv
    fi

    ${MultiqcTable.header('scgs_taxvamb', 'TaxVAMB Binning', 'Sample\tClusters\tClustered contigs\tClustered bases (bp)\tStatus')}
    stats=\$(if [ -f ${prefix}/vaevae_clusters_metadata.tsv ]; then
        awk -F '\\t' 'NR > 1 { clusters++; contigs += \$6; bases += \$5 }
            END { printf "%d\\t%d\\t%.0f", clusters, contigs, bases }' ${prefix}/vaevae_clusters_metadata.tsv
    else
        printf '0\\t0\\t0'
    fi)
    printf '%s\\t%s\\t%s\\n' ${MultiqcTable.rowLabel(meta.id.toString())} "\$stats" \
        "\$(tail -n 1 ${prefix}/status.tsv)" >> scgs_taxvamb_mqc.tsv
    mv scgs_taxvamb_mqc.tsv ${prefix}/${prefix}_taxvamb_mqc.tsv
    printf '${task.process}:\\n  vamb: %s\\n' "\$(vamb --version | sed 's/Vamb //')" > versions.yml
    """
}
