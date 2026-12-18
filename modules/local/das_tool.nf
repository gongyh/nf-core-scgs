nextflow.enable.types = true

process DAS_TOOL {
    tag "das_tool"
    label 'process_medium'
    conda "bioconda::das_tool=1.1.7"
    container 'biocontainers/das_tool:1.1.7--r44hdfd78af_1'

    input:
    assembly: Path
    raw_info: List<Object>


    output:
    record(bins: file('das_tool_bins', type: 'dir'), mqc: file('scgs_das_tool_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def my_labels = raw_info.findAll { entry -> entry instanceof String }.join(',')
    def my_files  = raw_info.findAll { entry -> entry instanceof java.nio.file.Path }.join(',')
    def args = task.ext.args ?: ''
    """
    mkdir -p das_tool_bins
    if [ -n "${my_files}" ]; then
        DAS_Tool -i ${my_files} \\
            -c ${assembly} \\
            -l ${my_labels} \\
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

    ${MultiqcTable.header('scgs_das_tool', 'DAS Tool Consensus Bins', 'Bin\tContigs\tAssembly size (bp)')}
    for bin in das_tool_bins/*.fa; do
        [ -f "\$bin" ] || continue
        name=\$(basename "\$bin" .fa)
        awk -v sample="\$name" '/^>/ { contigs++; next } { bases += length(\$0) }
        END { printf "%s\\t%d\\t%.0f\\n", sample, contigs, bases }' "\$bin" >> scgs_das_tool_mqc.tsv
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        das_tool: \$(DAS_Tool --version 2>&1 | grep version | sed 's/DAS Tool version //')
    END_VERSIONS
    """
}
