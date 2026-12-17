nextflow.enable.types = true

process MC_SKANI_DEREP {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::skani=0.2.2 conda-forge::python=3.11'
    container 'quay.io/biocontainers/skder:1.3.8--py311h3cb736e_1'

    input:
    tuple(meta: Map, euk_bins: Path)
    helper: Path

    output:
    record(meta: meta, representatives: file('skani_representatives', type: 'dir'), clusters: file('skani_clusters.tsv'),
        skani: file('skani.tsv'), mqc: file('scgs_mc_skani_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    mkdir -p skani_representatives
    shopt -s nullglob
    bins=(euk_bins/*.fasta)
    if [ \${#bins[@]} -gt 0 ]; then
        skani triangle -t ${task.cpus} --sparse -s 95 \${bins[@]} -o skani.tsv
    else
        : > skani.tsv
    fi
    python ${helper} \\
        --bins euk_bins \\
        --skani skani.tsv \\
        --clusters skani_clusters.tsv \\
        --representatives skani_representatives

    ${MultiqcTable.header('scgs_mc_skani', 'SCGS mc Eukaryotic Bin Dereplication', 'Sample\tEukaryotic bins\tRepresentatives\tClusters\tANI threshold')}
    printf '%s\\t%d\\t%d\\t%d\\t95\\n' ${MultiqcTable.rowLabel(meta.id.toString())} \\
        \${#bins[@]} \"\$(find skani_representatives -type f -name '*.fasta' | wc -l)\" \\
        \"\$(tail -n +2 skani_clusters.tsv | cut -f1 | sort -u | wc -l)\" \\
        >> scgs_mc_skani_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        skani: \$(skani --version 2>&1 | head -n 1)
        ani_threshold: '95'
    END_VERSIONS
    """
}
