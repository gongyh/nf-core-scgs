nextflow.enable.types = true

process TSNE {
    tag "$meta.id"
    label 'process_medium'

    conda "conda-forge::opentsne=1.0.0 conda-forge::h5py=3.9.0 conda-forge::numpy=1.25.0 conda-forge::pandas=2.0.2 bioconda::kpal=2.1.1 bioconda::perl-bioperl=1.7.8"
    container "scgs/mulled-v2-8905087433117c98a93e379c07447431e85bdd71:5402918794aa21f8f7e4b46973655d86142c9ffb-0"

    input:
    tuple(meta: Map, contigs: Path)

    output:
    record(meta: meta, tsv: file("${prefix}_tsne.tsv"), mqc: file('scgs_tsne_mqc.tsv', optional: true))
    topic:
    file('versions.yml') >> 'versions'

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def min_contigs = meta.assembly_source ? 4 : 1
    """
    filtered=${prefix}.ctg1k.fasta
    faFilterByLen.pl ${contigs} 1000 > "\$filtered"
    if [ "\$(grep -c '^>' "\$filtered")" -ge ${min_contigs} ]; then
        kpal count -k 4 -r "\$filtered" ${prefix}.4mer
        kmer_tsne.py ${prefix}.4mer ${prefix}_tsne.tsv ${task.cpus}
        cat > scgs_tsne_mqc.tsv <<'EOF'
    # id: scgs_tsne
    # section_name: Contig Composition t-SNE
    # plot_type: scatter
    # pconfig:
    #   id: scgs_tsne_scatter
    #   xlab: Dimension 1
    #   ylab: Dimension 2
    EOF
        awk -F '\\t' -v sample=${MultiqcTable.quote(meta.id.toString())} 'NR > 1 && NF >= 3 {
            printf "%s | %s\\t%s\\t%s\\n", sample, \$1, \$2, \$3
        }' "${prefix}_tsne.tsv" >> scgs_tsne_mqc.tsv
    else
        touch ${prefix}_tsne.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kpal: \$( kpal -v 2>&1 | grep version | sed 's/kpal version //' )
    END_VERSIONS
    """
}
