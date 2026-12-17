nextflow.enable.types = true

process REBLOBTOOLS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::blobtools=1.1.1=py_1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/blobtools:1.1.1--py_1' :
        'biocontainers/blobtools:1.1.1--py_1' }"

    input:
    tuple(meta: Map, contigs: Path, anno: Path, uniprot_anno: Path, has_uniprot: Boolean, bam: Path, bai: Path)
    db: Path

    output:
    record(meta: meta, tax: file("*/*.blobDB*table.txt"), contigs: file("*.fasta", includeInputs: true), tax_split: file("*", type: "dir"), mqc: file('scgs_blobtools_mqc.tsv'))
    topic:
    file("versions.yml") >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def uniprot_anno_cmd = has_uniprot ? "-t $uniprot_anno" : ""
    """
    mkdir -p ${prefix}
    blobtools create -i $contigs -t $anno $uniprot_anno_cmd -b $bam -o ${prefix}/${prefix} \
        --db $db
    blobtools view -i ${prefix}/${prefix}.blobDB.json -r all -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r phylum --format pdf -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r order --format pdf -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r family --format pdf -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r genus --format pdf -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r species --format pdf -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r phylum --format png -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r order --format png -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r family --format png -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r genus --format png -o ${prefix}/
    blobtools plot -i ${prefix}/${prefix}.blobDB.json --filelabel --notitle -l 200 -r species --format png -o ${prefix}/

    ${MultiqcTable.header('scgs_blobtools', 'BlobTools Contig Taxonomy', 'Sample and phylum\tContigs\tAssembly size (bp)')}
    awk -F '\\t' -v sample=${MultiqcTable.quote(meta.id.toString())} '
        /^##/ { next }
        /^# / {
            for (i = 1; i <= NF; i++) {
                if (\$i == "length") length_col = i
                if (\$i == "phylum" || \$i ~ /^phylum[.]t[.]/) phylum_col = i
            }
            next
        }
        length_col && phylum_col && NF >= length_col && NF >= phylum_col {
            phylum = \$phylum_col == "" ? "Unassigned" : \$phylum_col
            contigs[phylum]++
            bases[phylum] += \$length_col
        }
        END {
            for (phylum in contigs) {
                printf "%s | %s\\t%d\\t%.0f\\n", sample, phylum, contigs[phylum], bases[phylum]
            }
        }
    ' "${prefix}"/*.blobDB*table.txt | LC_ALL=C sort >> scgs_blobtools_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blobtools: \$(echo \$(blobtools -v 2>&1) | sed 's/^.*blobtools v//; s/Using.*\$//')
    END_VERSIONS
    """
}
