nextflow.enable.types = true

process MC_DAS_TOOL {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::das_tool=1.1.7'
    container 'biocontainers/das_tool:1.1.7--r44hdfd78af_1'

    input:
    tuple(meta: Map, assembly: Path, prok_assignments: Path)

    stage:
    stageAs prok_assignments, 'prok_assignments'

    output:
    record(meta: meta, bins: file('das_tool_bins', type: 'dir'), mqc: file('scgs_mc_das_tool_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def args = task.ext.args ?: ''
    """
    mkdir -p das_tool_bins
    shopt -s nullglob
    files=(prok_assignments/*.tsv)
    input_files=()
    labels=()
    for assignment in \"\${files[@]}\"; do
        if [ -s \"\$assignment\" ]; then
            input_files+=(\"\$assignment\")
            labels+=(\"\$(basename \"\$assignment\" .tsv)\")
        fi
    done
    if [ \${#input_files[@]} -gt 0 ]; then
        joined_files=\"\$(IFS=,; echo \"\${input_files[*]}\")\"
        joined_labels=\"\$(IFS=,; echo \"\${labels[*]}\")\"
        DAS_Tool -i \"\$joined_files\" \\
            -c ${assembly} \\
            -l \"\$joined_labels\" \\
            -o das_tool_result \\
            -t ${task.cpus} \\
            ${args} \\
            --write_bins
        if [ -d das_tool_result_DASTool_bins ]; then
            cp das_tool_result_DASTool_bins/*.fa das_tool_bins/ 2>/dev/null || true
        elif [ -d das_tool_result_bins ]; then
            cp das_tool_result_bins/*.fa das_tool_bins/ 2>/dev/null || true
        fi
    fi

    ${MultiqcTable.header('scgs_mc_das_tool', 'SCGS mc Prokaryotic DAS Tool Bins', 'Sample\tBin\tContigs\tAssembly size (bp)')} 
    for bin in das_tool_bins/*.fa; do
        [ -f \"\$bin\" ] || continue
        name=\$(basename \"\$bin\" .fa)
        awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} -v name=\"\$name\" \\
            '/^>/ { contigs++; next } { bases += length(\$0) } \\
            END { printf "%s\\t%s\\t%d\\t%.0f\\n", sample, name, contigs, bases }' \"\$bin\" \\
            >> scgs_mc_das_tool_mqc.tsv
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        das_tool: \$(DAS_Tool --version 2>&1 | grep version | sed 's/DAS Tool version //')
    END_VERSIONS
    """
}
