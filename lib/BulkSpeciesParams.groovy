class BulkSpeciesParams {
    static Map validate(Map params, boolean scgs) {
        if (params.bulk_abundance == null) return [:]
        if (!params.bulk_abundance.toString().trim()) {
            throw new IllegalArgumentException('--bulk_abundance must point to a Sylph relative-abundance TSV')
        }
        if (!BooleanParams.value(params, 'gtdbtk') || !params.gtdb) {
            throw new IllegalArgumentException('--bulk_abundance requires --gtdb and GTDB-Tk enabled (--gtdbtk true)')
        }
        if (scgs) {
            if (!BooleanParams.value(params, 'split')) {
                throw new IllegalArgumentException('SCGS --bulk_abundance requires --split')
            }
            if (!BooleanParams.value(params, 'blastn') || !params.nt_db ||
                !BooleanParams.value(params, 'blob') || !params.blob_db) {
                throw new IllegalArgumentException('SCGS --bulk_abundance requires contig taxonomy for --split: enable --blastn and --blob and supply --nt_db and --blob_db')
            }
            if (BooleanParams.value(params, 'split_euk') && !params.eukcc_db) {
                throw new IllegalArgumentException('SCGS --bulk_abundance with --split_euk requires --eukcc_db')
            }
        }

        def top = params.bulk_top_n.toString()
        if (!top.isInteger() || top.toInteger() < 1) {
            throw new IllegalArgumentException('--bulk_top_n must be a positive integer')
        }
        def minimum = params.bulk_min_abundance_pct.toString()
        if (!minimum.isBigDecimal() || minimum.toBigDecimal() < 0 || minimum.toBigDecimal() > 100) {
            throw new IllegalArgumentException('--bulk_min_abundance_pct must be a percentage from 0 to 100')
        }
        return [top_n: top.toInteger(), min_pct: Float.valueOf(minimum)]
    }
}
