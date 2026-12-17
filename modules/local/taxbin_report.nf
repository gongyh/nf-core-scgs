nextflow.enable.types = true

process TAXBIN_REPORT {
    label 'process_single'

    conda 'conda-forge::python=3.10'
    container 'scgs/mulled-v2-28c5d03d1ac8475499ba2a43715feecc3e991223:c795f73b9d282e25900663d2b634c26711c5b8a4-0'

    input:
    manifests: List<Path>
    checkm: List<Path>
    eukcc: List<Path>

    stage:
    stageAs manifests, 'manifests/*'
    stageAs checkm, 'checkm/*'
    stageAs eukcc, 'eukcc/*'

    output:
    record(table: file('bins.tsv'), passed: file('passed_prokaryotes.txt'), mqc: file('scgs_taxbin_mqc.tsv'))

    script:
    """
    taxbin.py summarize
    ${MultiqcTable.header('scgs_taxbin', 'TaxBin Quality', 'Bin\tSample\tDomain\tTaxon\tEstimator\tCompleteness (%)\tContamination (%)\tStatus')}
    awk -F '\\t' 'NR > 1 { OFS="\\t"; print \$2, \$1, \$3, \$6, \$9, \$10, \$11, \$12 }' bins.tsv >> scgs_taxbin_mqc.tsv
    """
}
