class MultiqcTable {
    static String quote(String text) {
        "'" + text.replace("'", "'\"'\"'") + "'"
    }

    static String rowLabel(String text) {
        quote('"' + text + '"')
    }

    static String header(String section, String title, String columns) {
        def lines = [
            "# id: ${section}",
            "# section_name: ${title}",
            '# plot_type: table',
            '# pconfig:',
            "#   id: ${section}_table",
            columns,
        ]
        "printf '%s\\n' ${lines.collect { line -> quote(line.toString()) }.join(' ')} > ${section}_mqc.tsv"
    }

    static String genbank(String path, String sample, String annotator) {
        def label = quote("${sample} (${annotator})")
        def input = quote(path)
        """
        if [ -s $input ]; then
            ${header('scgs_annotation', 'Genome Annotation', 'Genome and annotator\tCDS\trRNA\ttRNA\tncRNA\tGenes')}
            awk -v sample=$label '
                /^FEATURES/ { features = 1; next }
                /^(ORIGIN|CONTIG|\\/\\/)/ { features = 0 }
                features && /^     [^ ]/ {
                    key = substr(\$0, 6, 16)
                    sub(/ +\$/, "", key)
                    count[key]++
                }
                END {
                    printf "%s\\t%d\\t%d\\t%d\\t%d\\t%d\\n",
                        sample, count["CDS"], count["rRNA"], count["tRNA"], count["ncRNA"], count["gene"]
                }
            ' $input >> scgs_annotation_mqc.tsv
        fi
        """.stripIndent()
    }
}
