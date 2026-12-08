nextflow.enable.types = true

process SPLIT_CHECKM_EUKCC {
    label 'process_medium'

    conda "bioconda::checkm-genome=1.2.1 bioconda::augustus=3.5.0=pl5321h700735d_3 bioconda::tantan=40 conda-forge::biopython=1.81 conda-forge::typer=0.9.0 conda-forge::numpy=1.25.0 bioconda::eukcc=2.1.0"
    container "scgs/mulled-v2-28c5d03d1ac8475499ba2a43715feecc3e991223:c795f73b9d282e25900663d2b634c26711c5b8a4-0"

    input:
    spades: Bag<Path>
    blob: Bag<Path>
    prokka: Bag<Path>
    kofam: Bag<Path>
    db: Path
    split_bac_level: String
    split_euk_level: String

    stage:
    stageAs spades, 'results/spades/*'
    stageAs blob, 'results/blob/*'
    stageAs prokka, 'results/prokka/*'
    stageAs kofam, 'results/kofam/*'

    output:
    record(output: file("split", type: "dir"), fa: files("split/fa/*.fasta", optional: true), csv: files("split/*.csv"), mqc: file('split/scgs_split_checkm_mqc.tsv'), eukcc_mqc: file('split/scgs_split_eukcc_mqc.tsv'))
    topic:
    file("split/versions.yml") >> 'versions'

    script:
    """
    cli.py tools scgs_split --level-bacteria ${split_bac_level} --level-eukaryota ${split_euk_level}
    cd split
    if [ ! -d fa ];then
        mkdir fa
    fi
    samples=(`ls -d *_${split_bac_level}_Bacteria | sed 's/_${split_bac_level}_Bacteria//g'`)
    for sample in \${samples[*]}; do
        mkdir -p \${sample}_${split_bac_level}_checkM
        checkm lineage_wf -t ${task.cpus} --tab_table -f \${sample}_${split_bac_level}_checkM.tsv -x fasta \${sample}_${split_bac_level}_Bacteria \${sample}_${split_bac_level}_checkM || echo "Ignore internal errors!"
        cd \${sample}_${split_euk_level}_Eukaryota
        if ls *.fasta >/dev/null 2>&1;
        then
            contigs=(`ls *.fasta`)
            for contig in \${contigs[*]};do
                prefix=\${contig%.fasta}
                # clean id
                cat \$contig | sed 's/_length.*\$//g' > \${prefix}_clean.fasta
                eukcc single --db ../../$db --out \${prefix} --threads ${task.cpus} \${prefix}_clean.fasta || echo "Ignore minor errors of eukcc!"
            done
        fi
        cd ../
    done
    prepare_fa.py
    if [ "`ls -A fa`" == "" ];then
        touch fa/no_fasta.txt
        echo "No splited fasta with integrity greater than 40% and contamination less than 10%" > fa/no_fasta.txt
    fi

    ${MultiqcTable.header('scgs_split_checkm', 'Split Bin Quality (CheckM)', 'Bin\tCompleteness (%)\tContamination (%)')}
    for quality in *_checkM.tsv; do
        [ -f "\$quality" ] || continue
        assembly=\$(basename "\$quality" _checkM.tsv)
        awk -F '\\t' -v assembly="\$assembly" '
            NR == 1 {
                for (i = 1; i <= NF; i++) {
                    if (\$i == "Bin Id") bin_col = i
                    if (\$i == "Completeness") complete_col = i
                    if (\$i == "Contamination") contam_col = i
                }
                next
            }
            bin_col && complete_col && contam_col && \$bin_col != "" && \$complete_col != "" && \$contam_col != "" {
                printf "%s | %s\\t%s\\t%s\\n", assembly, \$bin_col, \$complete_col, \$contam_col
            }
        ' "\$quality" >> scgs_split_checkm_mqc.tsv
    done

    ${MultiqcTable.header('scgs_split_eukcc', 'Split Bin Quality (EukCC)', 'Bin\tCompleteness (%)\tContamination (%)')}
    for quality in *_Eukaryota/*/eukcc.tsv; do
        [ -f "\$quality" ] || continue
        directory=\$(dirname "\$quality")
        bin="\$(basename "\$(dirname "\$directory")") | \$(basename "\$directory")"
        awk -F '\\t' -v bin="\$bin" 'NR > 1 && \$2 != "" && \$3 != "" {
            print bin "\\t" \$2 "\\t" \$3
        }' "\$quality" >> scgs_split_eukcc_mqc.tsv
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        augustus: 3.5.0
        tantan: 40
        checkm: \$( checkm 2>&1 | grep '...:::' | sed 's/.*CheckM v//;s/ .*//' )
        eukcc: \$(echo \$(eukcc -v 2>&1) | sed 's/^.*EukCC version //; s/Using.*\$//')
    END_VERSIONS
    """
}
