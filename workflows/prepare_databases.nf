nextflow.enable.types = true


def helpMessage() {
    log.info nfcoreHeader()
    log.info"""

    Usage:

    nextflow run gongyh/nf-core-scgs --prepare_databases -profile docker

    Workflow selection:
    --prepare_databases           Run the database preparation workflow

    Database options:
    --db_type <list>              Comma-separated databases to prepare (default: all)
    Available: checkm2, kofam, eggnog, kraken2,
                                    kraken1, krona, gtdb, blob, metabuli, genomad, nt, core_nt,
                                    bakta, pgap, dnaberts, eukcc, mdmcleaner, fcs_gx, all
    'all' prepares both nt and core_nt for BLAST.

    Output and execution:
    --outdir <path>               Output directory for prepared databases (default: ./databases)
    --monochrome_logs             Disable coloured log output
    --help                        Display this help message
    -profile                      Configuration profile(s), for example: docker, singularity, conda
    """.stripIndent()
}

/*
 * Import modules
 */
include { CHECKM2_DBDOWNLOAD        } from '../modules/local/checkm2_download'
include { KOFAM_DBDOWNLOAD          } from '../modules/local/kofam_download'
include { EGGNOG_DBDOWNLOAD         } from '../modules/local/eggnog_download'
include { KRAKEN2_DBDOWNLOAD        } from '../modules/local/kraken2_download'
include { GTDB_DBDOWNLOAD           } from '../modules/local/gtdb_download'
include { BLOB_DBDOWNLOAD           } from '../modules/local/blob_download'
include { METABULI_DBDOWNLOAD       } from '../modules/local/metabuli_download'
include { GENOMAD_DBDOWNLOAD        } from '../modules/local/genomad_download'
include { NT_DBDOWNLOAD             } from '../modules/local/nt_download'
include { BAKTA_DBDOWNLOAD          } from '../modules/local/bakta_download'
include { PGAP_DBDOWNLOAD           } from '../modules/local/pgap_download'
include { KRAKEN1_DBDOWNLOAD        } from '../modules/local/kraken1_download'
include { KTUPDATETAXONOMY as KRONA_DBDOWNLOAD } from '../modules/local/ktupdatetaxonomy'
include { DNABERTS_DBDOWNLOAD       } from '../modules/local/dnaberts_download'
include { EUKCC_DBDOWNLOAD          } from '../modules/local/eukcc_download'
include { MDMCLEANER_DBDOWNLOAD     } from '../modules/local/mdmcleaner_download'
include { FCSGX_DBDOWNLOAD          } from '../modules/local/fcsgx_download'
include { GET_SOFTWARE_VERSIONS     } from '../modules/local/get_software_versions/main'

/*
 * Workflow
 */
workflow PREPARE_DATABASES {
    main:
    BooleanParams.validate(params)
    params.db_type = "all"
    ch_published = channel.empty()

    def db_types = params.db_type.toLowerCase().split(',').collect { db_type -> db_type.trim() }

    // CheckM2 database
    if (db_types.contains("all") || db_types.contains("checkm2")) {
        checkm2_download = CHECKM2_DBDOWNLOAD()
        ch_published = ch_published.mix(checkm2_download.map { result -> [destination: '.', artifact_id: 'database_checkm2', files: result.db] })
        log.info "Prepared CheckM2 database: ${params.outdir}/checkm2_db"
    }

    // KOfam database
    if (db_types.contains("all") || db_types.contains("kofam")) {
        kofam_download = KOFAM_DBDOWNLOAD()
        ch_published = ch_published.mix(kofam_download.map { result -> [destination: '.', artifact_id: 'database_kofam', files: result.db] })
        log.info "Prepared KOfam database: ${params.outdir}/kofam_db"
    }

    // EggNOG database
    if (db_types.contains("all") || db_types.contains("eggnog")) {
        eggnog_download = EGGNOG_DBDOWNLOAD()
        ch_published = ch_published.mix(eggnog_download.map { result -> [destination: '.', artifact_id: 'database_eggnog', files: result.db] })
        log.info "Prepared EggNOG database: ${params.outdir}/eggnog_db"
    }

    // Kraken2 database
    if (db_types.contains("all") || db_types.contains("kraken2")) {
        kraken2_download = KRAKEN2_DBDOWNLOAD()
        ch_published = ch_published.mix(kraken2_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared Kraken2 database: ${params.outdir}/kraken2_db"
    }

    // Kraken1 database
    if (db_types.contains("all") || db_types.contains("kraken1")) {
        kraken1_download = KRAKEN1_DBDOWNLOAD()
        ch_published = ch_published.mix(kraken1_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared Kraken1 database: ${params.outdir}/kraken1_db"
    }

    // Krona taxonomy
    if (db_types.contains("all") || db_types.contains("krona")) {
        krona_download = KRONA_DBDOWNLOAD()
        ch_published = ch_published.mix(krona_download.map { result -> [destination: 'krona_db', files: result.taxonomy] })
        log.info "Prepared Krona taxonomy: ${params.outdir}/krona_db/taxonomy.tab"
    }

    // GTDB database
    if (db_types.contains("all") || db_types.contains("gtdb")) {
        gtdb_download = GTDB_DBDOWNLOAD()
        ch_published = ch_published.mix(gtdb_download.map { result -> [destination: '.', artifact_id: 'database_gtdb', files: result.db] })
        log.info "Prepared GTDB database: ${params.outdir}/gtdb_db"
    }

    // Blobtools database
    if (db_types.contains("all") || db_types.contains("blob")) {
        blob_download = BLOB_DBDOWNLOAD()
        ch_published = ch_published.mix(blob_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared Blobtools database: ${params.outdir}/blob_db"
    }

    // MetaBuli database
    if (db_types.contains("all") || db_types.contains("metabuli")) {
        metabuli_download = METABULI_DBDOWNLOAD()
        ch_published = ch_published.mix(metabuli_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared MetaBuli database: ${params.outdir}/metabuli_db"
    }

    // GENOMAD database
    if (db_types.contains("all") || db_types.contains("genomad")) {
        genomad_download = GENOMAD_DBDOWNLOAD()
        ch_published = ch_published.mix(genomad_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared GENOMAD database: ${params.outdir}/genomad_db"
    }

    // NCBI nucleotide databases
    def blast_db_names = ['nt', 'core_nt'].findAll { name ->
        db_types.contains('all') || db_types.contains(name)
    }
    if (blast_db_names) {
        nt_download = NT_DBDOWNLOAD(channel.fromList(blast_db_names))
        ch_published = ch_published.mix(nt_download.map { result -> [destination: '.', files: result.db] })
        blast_db_names.each { name -> log.info "Preparing NCBI ${name} database in ${params.outdir}/${name}_db" }
    }

    // Bakta database
    if (db_types.contains("all") || db_types.contains("bakta")) {
        bakta_download = BAKTA_DBDOWNLOAD()
        ch_published = ch_published.mix(bakta_download.map { result -> [destination: '.', artifact_id: 'database_bakta', files: result.db] })
        log.info "Prepared Bakta database: ${params.outdir}/bakta_db"
    }

    // PGAP annotation and TaxCheck data
    if (db_types.contains("all") || db_types.contains("pgap")) {
        pgap_download = PGAP_DBDOWNLOAD()
        ch_published = ch_published.mix(pgap_download.map { result -> [destination: '.', files: result.db] })
        log.info "Preparing PGAP database in ${params.outdir}/pgap_db"
    }

    // DNABERT-S model
    if (db_types.contains("all") || db_types.contains("dnaberts")) {
        dnaberts_download = DNABERTS_DBDOWNLOAD()
        ch_published = ch_published.mix(dnaberts_download.map { result -> [destination: '.', files: result.db] })
        log.info "Prepared DNABERT-S model: ${params.outdir}/dnaberts_db"
    }

    // EukCC database
    if (db_types.contains("all") || db_types.contains("eukcc")) {
        eukcc_download = EUKCC_DBDOWNLOAD()
        ch_published = ch_published.mix(eukcc_download.map { result -> [destination: '.', artifact_id: 'database_eukcc', files: result.db] })
        log.info "Prepared EukCC database: ${params.outdir}/eukcc_db"
    }

    if (db_types.contains("all") || db_types.contains("mdmcleaner")) {
        mdmcleaner_download = MDMCLEANER_DBDOWNLOAD()
        ch_published = ch_published.mix(mdmcleaner_download.map { result -> [destination: '.', files: result.db] })
        log.info "Preparing MDMcleaner database in ${params.outdir}/mdmcleaner_db"
    }

    if (db_types.contains('all') || db_types.contains('fcs_gx')) {
        fcsgx_download = FCSGX_DBDOWNLOAD()
        ch_published = ch_published.mix(fcsgx_download.map { result -> [destination: '.', files: result.db] })
        log.info "Preparing FCS-GX database in ${params.outdir}/fcs_gx_db"
    }

    // GET_SOFTWARE_VERSIONS
    software_versions = GET_SOFTWARE_VERSIONS (
        channel.topic('versions')
            .filter { version -> version instanceof Path }
            .unique()
            .collectFile(name: 'collated_versions.yml', newLine: true)
    )
    ch_published = ch_published.mix(software_versions.flatMap { result -> [
        [destination: 'pipeline_info', artifact_id: 'software_versions', files: result.yml],
        [destination: 'pipeline_info', files: result.mqc_yml]
    ] })

    log.info "Database preparation completed. All databases saved to: ${params.outdir}"

    emit:
    published = ch_published
}

def nfcoreHeader(){
    def monochrome = BooleanParams.value(params, 'monochrome_logs')
    def c_reset = monochrome ? '' : "\033[0m";
    def c_dim = monochrome ? '' : "\033[2m";
    def c_black = monochrome ? '' : "\033[0;30m";
    def c_green = monochrome ? '' : "\033[0;32m";
    def c_yellow = monochrome ? '' : "\033[0;33m";
    def c_blue = monochrome ? '' : "\033[0;34m";
    def c_purple = monochrome ? '' : "\033[0;35m";
    def c_cyan = monochrome ? '' : "\033[0;36m";
    def c_white = monochrome ? '' : "\033[0;37m";

    return """    ${c_dim}----------------------------------------------------${c_reset}
                                            ${c_green},--.${c_black}/${c_green},-.${c_reset}
    ${c_blue}        ___     __   __   __   ___     ${c_green}/,-._.--~\'${c_reset}
    ${c_blue}  |\\ | |__  __ /  ` /  \\ |__) |__         ${c_yellow}}  {${c_reset}
    ${c_blue}  | \\| |       \\__, \\__/ |  \\ |___     ${c_green}\\`-._,-`-,${c_reset}
                                            ${c_green}`._,._,'${c_reset}
    ${c_purple}  gongyh/nf-core-scgs Database Preparation v${workflow.manifest.version}${c_reset}
    ${c_dim}----------------------------------------------------${c_reset}
    """.stripIndent()
}
