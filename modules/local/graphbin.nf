nextflow.enable.types = true

process GRAPHBIN {
    label 'process_medium'

    conda "bioconda::graphbin=1.7.1--pyh7cba7a3_0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/graphbin:1.7.1--pyh7cba7a3_0' :
        'biocontainers/graphbin:1.7.1--pyh7cba7a3_0' }"

    input:
    contigs: Bag<Path>
    paths: Bag<Path>
    gfa: Bag<Path>
    cleaned: Bag<Path>
    csv: Bag<Path>

    stage:
    stageAs contigs, 'contigs/*'
    stageAs paths, 'paths/*'
    stageAs gfa, 'gfa/*'
    stageAs cleaned, 'cleaned/*'
    stageAs csv, 'csv/*'

    output:
    record(out_put: file("binning", type: "dir"))
    topic:
    file("versions.yml") >> 'versions'

    script:
    """
    mkdir binning
    samples=(`ls contigs/*.contigs.fasta | sed 's~contigs/~~g;s~.contigs.fasta~~g'`)
    for sample in \${samples[*]}; do
        mkdir -p "binning/\$sample" "graph_input/\$sample"
        graph_input="graph_input/\$sample"

        # A cleaned contig can use an original graph path only if its ID survived unchanged.
        awk '/^>/ { print substr(\$1, 2) }' "cleaned/\$sample.ctg1000.fasta" > "\$graph_input/cleaned.ids"
        awk 'NR == FNR { ids[\$1]; next } /^>/ { keep = substr(\$1, 2) in ids } keep' \\
            "\$graph_input/cleaned.ids" "contigs/\$sample.contigs.fasta" > "\$graph_input/contigs.fasta"
        awk '/^>/ { print substr(\$1, 2) }' "\$graph_input/contigs.fasta" > "\$graph_input/graph.ids"
        if [ -s "\$graph_input/graph.ids" ] && [ -f "csv/\$sample.bin.csv" ]; then
            awk -F, 'NR == FNR { ids[\$1]; next } \$1 in ids' \\
                "\$graph_input/graph.ids" "csv/\$sample.bin.csv" > "\$graph_input/binned.csv"
        fi
        if [ ! -s "\$graph_input/binned.csv" ]; then
            echo "GraphBin skipped for \$sample: no classified contigs with an unchanged SPAdes path." \\
                > "binning/\$sample/graphbin_skipped.txt"
            continue
        fi

        awk 'NR == FNR { ids[\$1]; next } /^NODE_/ { id = \$1; sub(/\\047\$/, "", id); keep = id in ids } keep' \\
            "\$graph_input/graph.ids" "paths/\$sample.contigs.paths" > "\$graph_input/contigs.paths"
        graphbin --assembler spades --graph "gfa/\$sample.contigs.gfa" --contigs "\$graph_input/contigs.fasta" \\
            --paths "\$graph_input/contigs.paths" --binned "\$graph_input/binned.csv" --output "binning/\$sample"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        graphbin: \$(echo \$(graphbin -v 2>&1) | sed 's/^.*graphbin, version //; s/Using.*\$//')
    END_VERSIONS
    """
}
