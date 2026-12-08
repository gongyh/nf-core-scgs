nextflow.enable.types = true

include { BAKTA } from '../../modules/local/bakta'
include { PGAP  } from '../../modules/local/pgap'
include { PROKKA } from '../../modules/local/prokka'

workflow ANNOTATE_PROKARYOTIC_GENOMES {
    take:
    genomes: Channel<Tuple>
    gtdb_taxa: Value<List<Path>>
    options: Map

    main:
    annotations = channel.empty()
    published_files = channel.empty()
    prokka_reports = channel.empty()

    fallback_genomes = genomes
    if (options.pgap) {
        def pgap_options = options.pgap
        gtdb_genera = gtdb_taxa.map { reports ->
            reports.isEmpty() ? [:] : ProkaryoticAnnotationParams.readGtdbGenera(reports[0])
        }
        genomes_by_organism = genomes.combine(gtdb_genera).map { meta, fasta, genera ->
            def organism = pgap_options.organisms[meta.id.toString()] ?: pgap_options.organism ?: genera[fasta.baseName] ?: ''
            tuple(meta, fasta, organism as String)
        }.branch { meta, fasta, organism ->
            pgap: !organism.isEmpty()
            fallback: true
                return tuple(meta, fasta)
        }
        fallback_genomes = genomes_by_organism.fallback
        pgap = PGAP(genomes_by_organism.pgap, pgap_options.data_dir as Path, pgap_options.version as String)
        annotated = pgap.filter { result -> result.annotation_dir != null }
        annotations = annotated.map { result -> [meta: result.meta, faa: result.faa, gbk: result.gbk, mqc: result.mqc] }
        published_files = annotated.map { result -> [destination: 'pgap', files: result.annotation_dir] }
        fallback_genomes = fallback_genomes.mix(pgap
            .filter { result -> result.fallback_fasta != null }
            .map { result -> tuple(result.meta, result.fallback_fasta) })
    }

    if (options.fallback == 'bakta') {
        bakta = BAKTA(fallback_genomes, options.bakta_db as Path, options.proteins as List<Path>, [] as List<Path>)
        annotations = annotations.mix(bakta.map { result -> [meta: result.meta, faa: result.faa, gbk: result.gbk, mqc: result.mqc] })
        published_files = published_files.mix(bakta.map { result -> [destination: 'bakta', files: result.bakta_dir] })
    } else if (options.fallback == 'prokka') {
        prokka = PROKKA(fallback_genomes, options.proteins as List<Path>)
        annotations = annotations.mix(prokka.map { result -> [meta: result.meta, faa: result.faa, gbk: result.gbk, mqc: result.mqc] })
        published_files = published_files.mix(prokka.map { result -> [destination: 'prokka', files: [result.prokka_for_split, result.faa, result.gbk]] })
        prokka_reports = prokka.map { result -> result.prokka_for_split }
    }

    emit:
    proteins = annotations.filter { result -> result.faa.size() > 0 }.map { result -> tuple(result.meta, result.faa) }
    genbank = annotations.map { result -> tuple(result.meta, result.gbk) }
    annotation_mqc = annotations.map { result -> result.mqc }
    prokka_multiqc = prokka_reports
    published = published_files
}
