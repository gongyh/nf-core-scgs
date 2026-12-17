import groovy.json.JsonSlurper
import java.nio.file.Path
import nextflow.Nextflow

class ProkaryoticAnnotationParams {
    static final String DEFAULT_PGAP_VERSION = '2026-06-18.build8602'

    static Map resolve(Map params, def log, boolean gtdbAvailable) {
        def pgap = resolvePgap(params, log, gtdbAvailable)
        def baktaDb = resolveBakta(params.bakta_db, log)
        def fallback = baktaDb ? 'bakta' : 'prokka'
        def proteins = path(params.prokka_proteins)
        if (proteins && !proteins.isFile()) {
            throw new IllegalArgumentException("--prokka_proteins must point to an existing file: ${proteins}")
        }

        return [
            pgap: pgap,
            fallback: fallback,
            bakta_db: baktaDb,
            proteins: proteins ? [proteins] : [],
            summary: pgap ? "pgap with ANI taxonomy check (${fallback} fallback)" : fallback
        ]
    }

    private static Map resolvePgap(Map params, def log, boolean gtdbAvailable) {
        def installDir = path(params.pgap_dir)
        if (!installDir) return null

        def versionFile = installDir.resolve('VERSION')
        def version = ''
        try {
            if (versionFile.isFile()) version = versionFile.text.trim()
        } catch (IOException e) {
            log.warn("Skipping PGAP because ${versionFile} cannot be read: ${e.message}")
            return null
        }
        def dataDir = installDir.resolve("input-${version}")
        if (!(version ==~ /[0-9]{4}-[0-9]{2}-[0-9]{2}\.build[0-9]+/) ||
            !dataDir.resolve('.pgap_complete').isFile() ||
            !dataDir.resolve('.ani_complete').isFile()) {
            log.warn("Skipping PGAP because --pgap_dir lacks VERSION or installed PGAP and TaxCheck data: ${installDir}")
            return null
        }
        if (version != DEFAULT_PGAP_VERSION) {
            log.warn("Skipping PGAP because reference data ${version} do not match image ${DEFAULT_PGAP_VERSION}. Prepare matching data with --prepare_databases --db_type pgap.")
            return null
        }

        def organism = params.pgap_organism?.toString()?.trim() ?: ''
        def organismsFile = path(params.pgap_organisms)
        def organisms = [:]
        if (organismsFile) {
            try {
                organisms = readOrganisms(organismsFile)
            } catch (IOException | IllegalArgumentException e) {
                log.warn("Ignoring --pgap_organisms: ${e.message}")
            }
        }
        if (!organism && !organisms && !gtdbAvailable) {
            log.warn('Skipping PGAP because it requires GTDB-Tk classifications or an explicit organism name')
            return null
        }

        return [
            data_dir: dataDir,
            version: version,
            organism: organism,
            organisms: organisms
        ]
    }

    static Map readGtdbGenera(Path taxa) {
        def genera = [:]
        taxa.eachLine { line ->
            def fields = line.split('\t', 2)
            if (fields.size() != 2) return
            def rank = fields[1].split(';').find { it.startsWith('g__') }
            def genus = rank ? rank.substring(3).replaceFirst(/_[A-Z]+$/, '') : ''
            // Use named genera as ANI queries and skip empty ranks and GTDB placeholder names.
            if (genus ==~ /(?:Candidatus )?[A-Z][a-z]+/) genera[fields[0]] = genus
        }
        return genera
    }

    private static def resolveBakta(def value, def log) {
        def db = path(value)
        if (!db) return null

        // bakta_db download places the database in db or db-light under its output directory.
        def installedDb = [db, db.resolve('db'), db.resolve('db-light')].find { candidate ->
            isCompatibleBaktaDb(candidate)
        }
        if (installedDb) return installedDb
        log.warn("Skipping Bakta because --bakta_db does not contain a compatible Bakta 6.x database: ${db}")
        return null
    }

    private static boolean isCompatibleBaktaDb(def db) {
        // Bakta 1.11.x uses database schema 6 for both full and light databases.
        def versionFile = db.resolve('version.json')
        if (!versionFile.isFile() || !db.resolve('bakta.db').isFile()) return false
        try {
            def version = new JsonSlurper().parseText(versionFile.text)
            return version instanceof Map && version.major == 6 && version.type in ['full', 'light']
        } catch (IOException | groovy.json.JsonException ignored) {
            return false
        }
    }

    private static def path(def value) {
        return value ? Nextflow.file([glob: false], value.toString()) : null
    }

    private static Map readOrganisms(def tsv) {
        if (!tsv.isFile()) {
            throw new IllegalArgumentException("organism TSV file does not exist: ${tsv}")
        }
        def lines = tsv.readLines()
        if (!lines || lines.first() != 'id\torganism') {
            throw new IllegalArgumentException('--pgap_organisms requires a TSV with the header id<TAB>organism')
        }
        def organisms = [:]
        lines.drop(1).findAll { it.trim() }.each { line ->
            def columns = line.split('\t', -1)*.trim()
            if (columns.size() != 2 || !columns[0] || !columns[1] || organisms.containsKey(columns[0])) {
                throw new IllegalArgumentException("Invalid or duplicate id in --pgap_organisms: ${line}")
            }
            organisms[columns[0]] = columns[1]
        }
        return organisms
    }
}
