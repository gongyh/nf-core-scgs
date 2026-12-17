nextflow.enable.types = true

process HELIXER {
    tag "$meta.id"
    label 'process_gpu'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8' :
        'gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8' }"

    input:
    tuple(meta: Map, contigs: Path)
    model: Path
    extractor: Path

    output:
    record(meta: meta, faa: file("${prefix}.faa"), gff: file("${prefix}.gff3"),
        out_put: files("${prefix}*"), mqc: file('scgs_helixer_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    model_path = model.name
    extractor_path = extractor.name
    """
    cat $contigs | sed 's/_length.*\$//g' > ${prefix}_clean.fasta
    mkdir -p tmp
    case "${model_path}" in
        *fungi*) subsequence_length=21384 ;;
        *land_plant*) subsequence_length=64152 ;;
        *) subsequence_length=213840 ;;
    esac

    Helixer.py \\
        --fasta-path ${prefix}_clean.fasta \\
        --model-filepath "${model_path}" \\
        --subsequence-length "\$subsequence_length" \\
        --species "${meta.id}" \\
        --post-threads ${task.cpus} \\
        --gff-output-path ${prefix}.gff3
    python3 "${extractor_path}" --fasta ${prefix}_clean.fasta --gff ${prefix}.gff3 --output ${prefix}.faa

    cat > scgs_helixer_mqc.tsv <<'EOF'
# id: scgs_helixer
# section_name: Helixer Gene Prediction
# plot_type: table
EOF
    printf 'Sample\\tPredicted protein sequences\\n' >> scgs_helixer_mqc.tsv
    awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} '/^>/ { proteins++ }
        END { printf "%s\\t%d\\n", sample, proteins + 0 }' "${prefix}.faa" >> scgs_helixer_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        helixer: \$(python3 -c 'from importlib.metadata import version; print(version("helixer"))' 2>/dev/null || echo unknown)
    END_VERSIONS
    """
}
