nextflow.enable.types = true

process COMPLETENESS {
    tag "$meta.id"
    label 'process_medium'

    conda "conda-forge::python=3.10.14 bioconda::odgi=0.8.4 bioconda::seqkit=2.8.0 bioconda::gfapy=1.2.3 bioconda::clustalw=2.1 bioconda::gffread=0.12.7 bioconda::aster=1.16 bioconda::blast=2.15.0 conda-forge::biopython=1.83 conda-forge::toytree=3.0.1 conda-forge::pandas=2.2.1 conda-forge::numpy=1.26.4 conda-forge::prettytable=3.10.0 bioconda::mummer4=4.0.0rc"
    container "scgs/mulled-v2-089d7a065ba2c540b6ac7fe9ae1819e5e40ec7b4:23979f6d41a67b9e859697c2a8a32a23894041ee-0"

    input:
    tuple(meta: Map, contigs: Path, genus_name: String, pangenome_db: Path, core_genes_file: Path)

    output:
    record(meta: meta, txt: file("${prefix}/completeness.txt"), mqc: file('scgs_mgpg_mqc.tsv'))

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mgpgtools.py core -db $pangenome_db -name $genus_name -fasta $contigs -coreGenes $core_genes_file -outdir ${prefix}
    ${MultiqcTable.header('scgs_mgpg', 'MGPG Core Gene Completeness', 'Sample\tCore gene completeness (%)')}
    awk -F ': ' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '\$1 == "Core Gene Completeness" {
        printf "%s\\t%.2f\\n", sample, 100 * \$2
    }' "${prefix}/completeness.txt" >> scgs_mgpg_mqc.tsv

    """
}
