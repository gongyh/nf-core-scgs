import java.nio.file.Path
import java.nio.file.Files
import nextflow.Nextflow

class CheckM2Params {
    static Path resolve(Object value) {
        Path database = Nextflow.file([glob: false], value.toString())
        if (database.isDirectory()) {
            database = database.resolve('uniref100.KO.1.dmnd')
        }
        if (!database.fileName.toString().endsWith('.dmnd') || !database.isFile() || !Files.isReadable(database)) {
            throw new IllegalArgumentException("--checkm2_db must point to a readable .dmnd file or a directory containing uniref100.KO.1.dmnd (got ${value})")
        }
        return database
    }
}
