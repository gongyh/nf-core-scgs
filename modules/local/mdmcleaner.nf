nextflow.enable.types = true

process MDMCLEANER {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::mdmcleaner=0.8.7=pyh7cba7a3_0'
    container 'quay.io/biocontainers/mdmcleaner:0.8.7--pyh7cba7a3_0'

    input:
    tuple(meta: Map, assembly: Path)
    db: Path
    is_pasa: Boolean

    stage:
    stageAs assembly, 'input/sag.fasta'
    stageAs db, 'mdm_db'

    output:
    record(
        meta: meta,
        cleaned_assembly: file('*.{ctg1000,pasa1000}.fasta'),
        compact_assembly: file('*.{ctgs,pasa}.fasta'),
        reports: file('reports', type: 'dir'),
        mqc: file('scgs_mdmcleaner_mqc.tsv')
    )

    topic:
    file('versions.yml') >> 'versions'

    script:
    def cleaned_name = "${meta.id}.${is_pasa ? 'pasa1000' : 'ctg1000'}.fasta"
    def compact_name = "${meta.id}.${is_pasa ? 'pasa' : 'ctgs'}.fasta"
    """
    if [[ ! -s input/sag.fasta ]]; then
        echo 'MDMcleaner received an empty SAG assembly after FCS-adaptor filtering' >&2
        exit 1
    fi

    mdmcleaner set_configs --scope local --db_basedir "\$PWD/mdm_db"
    mdmcleaner clean -i input/sag.fasta -o mdm_results -t ${task.cpus}
    # MDMcleaner can report a failed genome and still return exit code zero.
    if [[ -s overview_errorlist.txt ]]; then
        cat overview_errorlist.txt >&2
        exit 1
    fi

    mkdir reports
    cp mdm_results/sag/fullcontiginfos_beforecleanup.tsv \\
        mdm_results/sag/sag_filtered_removed.fasta.gz \\
        mdm_results/sag/sag_filtered_need_evaluation_{low,high}.fasta.gz \\
        overview_all_before_cleanup.tsv reports/
    if [[ -f overview_refdb_ambiguities.tsv ]]; then
        cp overview_refdb_ambiguities.tsv reports/
    fi

    # Filter by sequence ID to preserve the original SPAdes or PASA headers.
    gzip -dc reports/sag_filtered_removed.fasta.gz > removed.fasta
    awk '
        FILENAME == ARGV[1] { if (/^>/) removed[substr(\$1, 2)] = 1; next }
        /^>/ { keep = !(substr(\$1, 2) in removed) }
        keep
    ' removed.fasta input/sag.fasta > '${cleaned_name}'
    if [[ ! -s '${cleaned_name}' ]]; then
        echo 'MDMcleaner flagged every contig in the SAG assembly for removal' >&2
        exit 1
    fi
    sed -E 's/^(>[^[:space:]]+)_length_.*/\\1/' '${cleaned_name}' > '${compact_name}'

    ${MultiqcTable.header('scgs_mdmcleaner', 'MDMcleaner Decontamination', 'Sample\tRemoved contigs\tRemoved bases (bp)\tEvaluate low\tEvaluate high\tRetained contigs\tRetained bases (bp)\tRemoved bases (%)')}
    low=\$(gzip -dc reports/sag_filtered_need_evaluation_low.fasta.gz | awk '/^>/ { count++ } END { print count+0 }')
    high=\$(gzip -dc reports/sag_filtered_need_evaluation_high.fasta.gz | awk '/^>/ { count++ } END { print count+0 }')
    awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} -v low="\$low" -v high="\$high" '
        /^>/ { contigs[FILENAME]++; next }
        { bases[FILENAME] += length(\$0) }
        END {
            removed = bases[ARGV[1]]
            retained = bases[ARGV[2]]
            printf "%s\\t%d\\t%.0f\\t%d\\t%d\\t%d\\t%.0f\\t%.2f\\n", sample,
                contigs[ARGV[1]], removed, low, high, contigs[ARGV[2]], retained,
                removed + retained ? 100 * removed / (removed + retained) : 0
        }
    ' removed.fasta '${cleaned_name}' >> scgs_mdmcleaner_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mdmcleaner: '0.8.7'
    END_VERSIONS
    """
}
