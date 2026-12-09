nextflow.enable.types = true

process WHOKARYOTE {
    tag "$meta.id"
    label 'process_medium'

    conda 'bioconda::whokaryote=1.1.2=pyhdfd78af_0'
    container 'quay.io/biocontainers/whokaryote:1.1.2--pyhdfd78af_0'

    input:
    tuple(meta: Map, assembly: Path)

    stage:
    stageAs assembly, 'input/assembly.fasta'

    output:
    record(meta: meta, domain: file('domain.txt'), reports: file('reports', type: 'dir'), mqc: file('scgs_sag_domain_mqc.tsv'))

    topic:
    file('versions.yml') >> 'versions'

    script:
    """
    mkdir work reports
    awk '
        function finish() {
            if (id == "") return
            print id "\\t" length(seq) > "work/lengths.tsv"
            if (length(seq) >= 5000) {
                print ">" id "\\n" seq > "work/contigs5000.fasta"
            }
        }
        /^>/ { finish(); id = substr(\$1, 2); seq = ""; next }
        { seq = seq \$0 }
        END { finish() }
    ' input/assembly.fasta
    touch work/lengths.tsv
    printf 'contig\\tpredicted\\n' > reports/whokaryote_predictions_T.tsv
    if [[ -s work/contigs5000.fasta ]]; then
        prodigal -i work/contigs5000.fasta -o work/contigs_genes.gff -p meta -f gff -q
        # Whokaryote requires at least one contig with two predicted genes.
        if awk -F '\\t' '\$3 == "CDS" { if (++genes[\$1] > 1) found = 1 } END { exit !found }' work/contigs_genes.gff; then
            whokaryote.py --contigs input/assembly.fasta --gff work/contigs_genes.gff \\
                --outdir work --model T --threads ${task.cpus}
            cp work/whokaryote_predictions_T.tsv work/tiara_pred.txt reports/
        fi
    fi

    ${MultiqcTable.header('scgs_sag_domain', 'SAG Domain (Whokaryote + Tiara)', 'Sample\tDomain\tProkaryote bases (bp)\tEukaryote bases (bp)\tUnclassified bases (bp)\tTotal bases (bp)')}
    awk -F '\\t' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '
        FILENAME == ARGV[1] { if (FNR > 1) prediction[\$1] = \$2; next }
        { bases[prediction[\$1]] += \$2; total += \$2 }
        END {
            prok = bases["prokaryote"]
            euk = bases["eukaryote"]
            domain = "undetermined"
            if (total > 0 && prok >= 0.7 * total) domain = "prokaryote"
            if (total > 0 && euk >= 0.7 * total) domain = "eukaryote"
            print domain > "domain.txt"
            printf "%s\\t%s\\t%.0f\\t%.0f\\t%.0f\\t%.0f\\n", sample, domain, prok, euk, total - prok - euk, total
        }
    ' reports/whokaryote_predictions_T.tsv work/lengths.tsv >> scgs_sag_domain_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        whokaryote: '1.1.2'
    END_VERSIONS
    """
}
