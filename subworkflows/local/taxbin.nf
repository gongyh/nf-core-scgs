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
    eukaryotes = by_domain.eukaryote.map { meta, fasta ->
        if (!eukcc_db) error "TaxBin found eukaryotic bin ${meta.id}. Supply --eukcc_db to run EukCC."
        tuple(meta, fasta)
    }
    eukcc = EUKCC(eukaryotes, eukcc_db ?: file('/dev/null'))
    report = TAXBIN_REPORT(
        assigned.map { result -> result.manifest }.toList(),
        checkm.map { result -> result.txt }.toList(),
        eukcc.map { result -> result.out_put }.toList()
    )
    passing_ids = report.map { result -> [ids: result.passed.readLines().toSet()] }
    passing_prokaryotes = by_domain.prokaryote.combine(passing_ids)
        .filter { meta, _fasta, quality -> meta.id in quality.ids }
        .map { meta, fasta, _quality -> tuple(meta, fasta) }

    published_results = assigned.map { result ->
        [destination: "taxbin/samples/${result.meta.id}", files: [result.bins, result.manifest, result.assignments]]
    }.mix(
        checkm.map { result -> [destination: 'taxbin/checkm', files: [result.txt]] },
        eukcc.map { result -> [destination: 'taxbin/eukcc', files: [result.out_put]] },
        report.map { result -> [destination: 'taxbin', files: [result.table, result.mqc]] }
    )

    emit:
    genomes = passing_prokaryotes
    mqc = report.map { result -> result.mqc }
    published = published_results
}
