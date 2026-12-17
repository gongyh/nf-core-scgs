include { TAXBIN_ASSIGN } from '../../modules/local/taxbin_assign'
include { TAXBIN_REPORT } from '../../modules/local/taxbin_report'
include { CHECKM_LINEAGEWF } from '../../modules/local/checkm_lineagewf'
include { EUKCC } from '../../modules/local/eukcc'

workflow TAXBIN {
    take:
    assemblies
    taxonomy
    genes
    kos
    prok_rank
    euk_rank
    eukcc_db

    main:
    inputs = assemblies.join(taxonomy, failOnMismatch: true)
        .join(genes, remainder: true)
        .join(kos, remainder: true)
        .filter { _meta, assembly, _tax, _gff, _ko -> assembly != null }
        .map { meta, assembly, tax, gff, ko ->
            tuple(meta, assembly, tax, gff ? [gff] : [], ko ? [ko] : [])
        }
    assigned = TAXBIN_ASSIGN(inputs, prok_rank, euk_rank)
    bins = assigned.flatMap { result ->
        result.manifest.readLines().drop(1).collect { line ->
            def fields = line.split('\t', -1)
            def id = fields[1]
            tuple([id: id, sample: result.meta.id, domain: fields[2]], result.bins.resolve("${id}.fasta"))
        }
    }
    by_domain = bins.branch { meta, _fasta ->
        prokaryote: meta.domain == 'prokaryote'
        eukaryote: meta.domain == 'eukaryote'
    }

    checkm = CHECKM_LINEAGEWF(by_domain.prokaryote.collect { _meta, fasta -> fasta }, false)
    eukcc_dirs = channel.empty()
    if (eukcc_db) {
        eukcc = EUKCC(by_domain.eukaryote, eukcc_db)
        eukcc_dirs = eukcc.map { result -> result.out_put }
    }
    report = TAXBIN_REPORT(
        assigned.map { result -> result.manifest }.toList(),
        checkm.map { result -> result.txt }.toList(),
        eukcc_dirs.toList()
    )
    passing_ids = report.map { result -> [ids: result.passed.readLines().toSet()] }
    passing_prokaryotes = by_domain.prokaryote.combine(passing_ids)
        .filter { meta, _fasta, quality -> meta.id in quality.ids }
        .map { meta, fasta, _quality -> tuple(meta, fasta) }

    published_results = assigned.map { result ->
        [destination: "taxbin/samples/${result.meta.id}", files: [result.bins, result.manifest, result.assignments]]
    }.mix(
        checkm.map { result -> [destination: 'taxbin/checkm', files: [result.txt]] },
        eukcc_dirs.map { directory -> [destination: 'taxbin/eukcc', files: [directory]] },
        report.flatMap { result -> [
            [destination: 'taxbin', artifact_id: 'taxbin_summary', files: result.table],
            [destination: 'taxbin', files: result.mqc]
        ] }
    )

    emit:
    genomes = passing_prokaryotes
    binning = assigned.map { result -> tuple(result.meta, result.bins, result.assignments) }
    mqc = report.map { result -> result.mqc }
    published = published_results
}
