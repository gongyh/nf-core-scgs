nextflow.enable.types = true

process AUGUSTUS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::augustus=3.5.0=pl5321h700735d_3 tantan=40"
    container "scgs/mulled-v2-25b0c981ecfd8d3b08ff5d0fe770fa0aed57e827:2f3083f6f040a1f2ba35c3999b612686446fc7f3-0"

    input:
    tuple(meta: Map, contigs: Path)

    output:
    record(meta: meta, faa: file("${prefix}.aa"), out_put: files("${prefix}*"), mqc: file('scgs_augustus_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # clean id
    cat $contigs | sed 's/_length.*\$//g' > ${prefix}_clean.fasta
    # mask genome
    tantan ${prefix}_clean.fasta > ${prefix}_mask.fasta
    # gene prediction
    augustus --species=${params.augustus_species} --gff3=on --uniqueGeneId=true --protein=on --codingseq=on ${prefix}_mask.fasta > ${prefix}.gff
    # generate proteins
    getAnnoFasta.pl ${prefix}.gff

    ${MultiqcTable.header('scgs_augustus', 'AUGUSTUS Gene Prediction', 'Sample\tPredicted protein sequences')}
    awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '/^>/ { proteins++ }
        END { printf "%s\\t%d\\n", sample, proteins }' "${prefix}.aa" >> scgs_augustus_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        augustus: 3.5.0
        tantan: 40
    END_VERSIONS
    """
}
