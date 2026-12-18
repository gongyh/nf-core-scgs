nextflow.enable.types = true

process FCSGX {
    tag "$meta.id"
    label 'process_high'

    conda 'bioconda::ncbi-fcs-gx=0.5.5=h9948957_0'
    container 'quay.io/biocontainers/ncbi-fcs-gx:0.5.5--h9948957_0'

    input:
    tuple(meta: Map, assembly: Path, taxid: String)
    db: Path
    is_pasa: Boolean

    stage:
    stageAs assembly, 'input/sag.fasta'
    stageAs db, 'gxdb'

    output:
    record(
        meta: meta,
        cleaned_assembly: file('*.{ctg1000,pasa1000}.fasta'),
        compact_assembly: file('*.{ctgs,pasa}.fasta'),
        reports: file('reports', type: 'dir'),
        mqc: file('scgs_fcsgx_mqc.tsv')
    )

    topic:
    file('versions.yml') >> 'versions'

    script:
    def cleaned_name = MultiqcTable.quote("${meta.id}.${is_pasa ? 'pasa1000' : 'ctg1000'}.fasta")
    def compact_name = MultiqcTable.quote("${meta.id}.${is_pasa ? 'pasa' : 'ctgs'}.fasta")
    def compact_command = meta.assembly_source ? "cp ${cleaned_name} ${compact_name}" :
        "sed -E 's/^(>[^[:space:]]+)_length_.*/\\1/' ${cleaned_name} > ${compact_name}"
    """
    mkdir reports
    export GX_NUM_CORES=${task.cpus}
    run_gx.py --fasta input/sag.fasta --tax-id ${taxid} --gx-db gxdb \\
        --out-dir reports --out-basename sag --generate-logfile true
    gx clean-genome --input input/sag.fasta --action-report reports/sag.fcs_gx_report.txt \\
        --output ${cleaned_name} --contam-fasta-out reports/contaminants.fasta
    if ! grep -q '^>' ${cleaned_name}; then
        echo 'FCS-GX returned an empty assembly' >&2
        exit 1
    fi
    ${compact_command}

    ${MultiqcTable.header('scgs_fcsgx', 'FCS-GX Decontamination', 'Sample\tTarget TaxID\tExclude actions\tTrim actions\tMask actions\tReview actions\tInput bases (bp)\tRetained bases (bp)')}
    awk -F '\\t' -v sample=${MultiqcTable.rowLabel(meta.id.toString())} -v taxid=${taxid} '
        FILENAME == ARGV[1] { if (\$0 !~ /^#/) actions[\$5]++; next }
        !/^>/ { bases[FILENAME] += length(\$0) }
        END {
            printf "%s\\t%s\\t%d\\t%d\\t%d\\t%d\\t%.0f\\t%.0f\\n", sample, taxid,
                actions["EXCLUDE"], actions["TRIM"], actions["FIX"], actions["REVIEW"] + actions["REVIEW_RARE"],
                bases[ARGV[2]], bases[ARGV[3]]
        }
    ' reports/sag.fcs_gx_report.txt input/sag.fasta ${cleaned_name} >> scgs_fcsgx_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fcsgx: '0.5.5'
    END_VERSIONS
    """
}
