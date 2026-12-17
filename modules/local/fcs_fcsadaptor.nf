// Based on the MIT-licensed nf-core/modules fcs/fcsadaptor process.
nextflow.enable.types = true

process FCS_FCSADAPTOR {
    tag "${meta.id}"
    label 'process_low'
    // Nextflow's container launcher needs Bash, which is present in the upstream module's image.
    container 'docker.io/ncbi/fcs-adaptor:0.5.0'

    input:
    tuple(meta: Map, assembly: Path)
    mode: String
    min_length: Integer
    layout: String

    stage:
    stageAs assembly, 'input/assembly'

    output:
    record(
        meta: meta,
        cleaned_assembly: file('{cleaned.fasta,*.pasa1000.fasta,*.ctg1000.fasta}'),
        compact_assembly: file('*.{pasa,ctgs}.fasta', optional: true),
        adaptor_report: file('fcs_adaptor_report.txt'),
        log: file('fcs_adaptor.log'),
        pipeline_args: file('pipeline_args.yaml'),
        skipped_trims: file('skipped_trims.jsonl'),
        mqc: file('scgs_fcs_adaptor_mqc.tsv')
    )

    topic:
    file('versions.yml') >> 'versions'

    script:
    if (!(mode in ['prok', 'euk'])) error 'FCS-adaptor mode must be prok or euk'
    if (min_length < 1) error 'FCS-adaptor minimum contig length must be a positive integer'
    if (!(layout in ['minimeta', 'spades', 'pasa', 'imported'])) error 'Unknown FCS-adaptor assembly layout'
    def spades_headers = layout in ['spades', 'pasa']
    def assembly_name = layout == 'minimeta' ? 'cleaned.fasta' : "${meta.id}.${layout == 'pasa' ? 'pasa1000' : 'ctg1000'}.fasta"
    def compact_name = "${meta.id}.${layout == 'pasa' ? 'pasa' : 'ctgs'}.fasta"
    def scgs_args = spades_headers ? '--spades-headers' : ''
    def sample = spades_headers ? "${meta.id} (${layout == 'spades' ? 'SPAdes' : 'PASA'})" : meta.id.toString()
    def compact_command = spades_headers ? """
    sed -E 's/^(>[^[:space:]]+)_length_.*/\\1/' '${assembly_name}' > '${compact_name}'
    """ : ''
    def validate_input = layout == 'imported' ? """
    awk '
        function fail(message) { print message > "/dev/stderr"; failed = 1; exit 1 }
        /^>/ {
            if (id != "" && !has_sequence) fail("Empty FASTA sequence: " id)
            id = substr(\$1, 2)
            if (id == "") fail("Empty FASTA sequence ID")
            if (seen[id]++) fail("Duplicate FASTA sequence ID: " id)
            has_sequence = 0
            next
        }
        NF {
            if (id == "") fail("Sequence found before the first FASTA header")
            has_sequence = 1
        }
        END {
            if (failed) exit 1
            if (id == "") fail("No sequences found in FASTA")
            if (!has_sequence) fail("Empty FASTA sequence: " id)
        }
    ' "\$scratch/input.fasta"
    """ : ''
    """
    # FCS-adaptor expects FASTA headers that contain only the sequence ID.
    scratch=\$(mktemp -d ./fcs-work.XXXXXXXX)
    trap 'rm -rf -- "\$scratch"' EXIT
    gzip -cdf '${assembly}' | sed -E 's/^(>[^[:space:]]+).*/\\1/' > "\$scratch/input.fasta"
    ${validate_input}
    av_screen_x -o "\$scratch/screen" --${mode} "\$scratch/input.fasta"
    for report in fcs_adaptor_report.txt fcs_adaptor.log pipeline_args.yaml skipped_trims.jsonl; do
        cp "\$scratch/screen/\$report" .
    done

    gzip -cdf '${assembly}' |
        clean_fcs_adaptor.py fcs_adaptor_report.txt ${min_length} ${scgs_args} \\
            --multiqc-sample ${MultiqcTable.quote(sample)} > '${assembly_name}'
    ${compact_command}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fcsadaptor: '0.5.0'
    END_VERSIONS
    """
}
