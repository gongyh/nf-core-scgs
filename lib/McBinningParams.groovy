import java.nio.file.Path
import nextflow.Nextflow

class McBinningParams {
    static Map resolve(Map params) {
        def nt = databasePath(params.nt_db)
        def blob = databasePath(params.blob_db)
        def dnaberts = databasePath(params.DNABERTS_dir)
        def metabuli = databasePath(params.metabuli_db)
        def eukcc = databasePath(params.eukcc_db)
        def taxbinIssues = []
        def dcvbinIssues = []
        def taxvambIssues = []

        if (!BooleanParams.value(params, 'blastn')) taxbinIssues << 'enable --blastn'
        if (!BooleanParams.value(params, 'blob')) taxbinIssues << 'enable --blob'

        if (!nt) {
            taxbinIssues << 'supply --nt_db'
        } else if (!nt.isDirectory() || !['nt.nal', 'nt.nin', 'core_nt.nal', 'core_nt.nin'].any { nt.resolve(it).isFile() }) {
            taxbinIssues << "--nt_db must contain an nt or core_nt BLAST nucleotide database (got ${nt})"
        }
        if (!blob) {
            taxbinIssues << 'supply --blob_db'
        } else if (!blob.isFile()) {
            taxbinIssues << "--blob_db must point to a BlobTools nodesDB.txt file (got ${blob})"
        }

        if (!dnaberts) {
            dcvbinIssues << 'supply --DNABERTS_dir'
        } else if (!dnaberts.isDirectory() || !dnaberts.resolve('config.json').isFile() ||
            !['tokenizer.json', 'vocab.txt'].any { dnaberts.resolve(it).isFile() } ||
            !['pytorch_model.bin', 'pytorch_model.bin.index.json', 'model.safetensors', 'model.safetensors.index.json']
                .any { dnaberts.resolve(it).isFile() }) {
            dcvbinIssues << "--DNABERTS_dir must contain the DNABERT-S model configuration, tokenizer, and weights (got ${dnaberts})"
        }

        def metabuliDb = [metabuli, metabuli?.resolve('gtdb226')].find { hasMetabuliDatabase(it) }
        if (!metabuli) {
            taxvambIssues << 'supply --metabuli_db'
        } else if (!metabuliDb) {
            taxvambIssues << "--metabuli_db must contain Metabuli indexes (diffIdx, info, split) and taxonomy (got ${metabuli})"
        }

        def eukccDb = eukcc?.resolve('db_base/db_info.json')?.isFile() ? eukcc : null
        def eukccIssue = eukccDb ? null : (eukcc ?
            "--eukcc_db must contain db_base/db_info.json (got ${eukcc})" : 'supply --eukcc_db')
        return [
            issues: [TaxBin: taxbinIssues, DCVBin: dcvbinIssues, TaxVAMB: taxvambIssues],
            nt_db: nt, blob_db: blob, metabuli_db: metabuliDb,
            eukcc_db: eukccDb, eukcc_issue: eukccIssue
        ]
    }

    private static Path databasePath(Object value) {
        return value?.toString()?.trim() ? Nextflow.file([glob: false], value.toString()) : null
    }

    private static boolean hasMetabuliDatabase(Path directory) {
        if (!directory?.isDirectory() || !['diffIdx', 'info', 'split'].every { directory.resolve(it).isFile() }) {
            return false
        }
        return directory.resolve('taxonomyDB').isFile() ||
            ['names.dmp', 'nodes.dmp', 'merged.dmp'].every { directory.resolve("taxonomy/${it}").isFile() }
    }
}
