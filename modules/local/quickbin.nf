nextflow.enable.types = true

process QUICKBIN {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::bbmap=39.81'
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bbmap:39.81--h9b5c0a0_1' :
        'quay.io/biocontainers/bbmap:39.81--h9b5c0a0_1'}"

    input:
    tuple(meta: Map, assembly: Path)

    output:
    record(meta: meta, bins: file('bins', type: 'dir'), assignments: file('scaffolds2bin.tsv'), mqc_tsv: file('scgs_quickbin_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def fasta = MultiqcTable.quote(assembly.name)
    def heap = (task.memory.toMega() * 0.8).intValue()
    """
    mkdir -p bins
    if [ -s $fasta ]; then
        quickbin.sh -Xmx${heap}m in=$fasta 'out=bins/bin_%.fasta' flat=t threads=${task.cpus}
    fi

    shopt -s nullglob
    bins=(bins/bin_*.fasta)
    : > scaffolds2bin.tsv
    for bin in "\${bins[@]}"; do
        awk -v bin="\$(basename "\$bin" .fasta)" '/^>/ {print substr(\$1, 2) "\\t" bin}' "\$bin" >> scaffolds2bin.tsv
    done
    ${MultiqcTable.header('scgs_quickbin', 'QuickBin Binning', 'Sample\tBins\tBinned contigs')}
    printf '%s\\t%d\\t%d\\n' ${MultiqcTable.rowLabel(meta.id.toString())} "\${#bins[@]}" \
        "\$(wc -l < scaffolds2bin.tsv)" >> scgs_quickbin_mqc.tsv
    printf '${task.process}:\\n  bbmap: %s\\n' "\$(bbversion.sh)" > versions.yml
    """
}
