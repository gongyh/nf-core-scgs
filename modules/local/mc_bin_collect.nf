nextflow.enable.types = true

process MC_BIN_COLLECT {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple(meta: Map, domain_reports: List<Path>, euk_dirs: List<Path>, prok_files: List<Path>)

    stage:
    stageAs domain_reports, 'domain_reports/*'
    stageAs euk_dirs, 'euk_dirs/*'
    stageAs prok_files, 'prok_files/*'

    output:
    record(meta: meta, euk_bins: file('euk_bins', type: 'dir'), prok_assignments: file('prok_assignments', type: 'dir'),
        domains: file('domains.tsv'), mqc: file('scgs_mc_domain_mqc.tsv'))

    script:
    """
    mkdir -p euk_bins prok_assignments
    first=true
    for report in domain_reports/*; do
        [ -f "\$report" ] || continue
        if \$first; then
            cat "\$report" > domains.tsv
            first=false
        else
            tail -n +2 "\$report" >> domains.tsv
        fi
    done
    if \$first; then
        printf 'method\\tbin\\traw_domain\\tdomain\\tcontigs\\tprokaryote_bases\\teukaryote_bases\\tunclassified_bases\\ttotal_bases\\n' > domains.tsv
    fi
    if [ -d euk_dirs ]; then
        find euk_dirs -type f -name '*.fasta' -exec cp {} euk_bins/ \\;
    fi
    if [ -d prok_files ]; then
        find prok_files -type f -name '*.tsv' -exec cp {} prok_assignments/ \\;
    fi

    ${MultiqcTable.header('scgs_mc_domain', 'SCGS mc Bin Domains', 'Sample\tMethod\tBin\tRaw domain\tDomain\tTotal bases (bp)')} 
    awk -F '\\t' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} \\
        'NR > 1 { print sample "\\t" \$1 "\\t" \$2 "\\t" \$3 "\\t" \$4 "\\t" \$9 }' domains.tsv \\
        >> scgs_mc_domain_mqc.tsv
    """
}
