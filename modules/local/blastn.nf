nextflow.enable.types = true

process BLASTN {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::blast=2.13.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/blast:2.13.0--hf3cf87c_0' :
        'biocontainers/blast:2.13.0--hf3cf87c_0' }"

    input:
    tuple(meta: Map, contigs: Path)
    db: Path
    evalue: Float

    output:
    record(meta: meta, contigs: file("*.fasta", includeInputs: true), nt: file("*_nt.out"))
    topic:
    file("versions.yml") >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export BLASTDB="$db"
    if [[ -f "$db/nt.nal" || -f "$db/nt.nin" ]]; then
        db_name=nt
    elif [[ -f "$db/core_nt.nal" || -f "$db/core_nt.nin" ]]; then
        db_name=core_nt
    else
        echo "No core_nt or nt BLAST database found in $db (--nt_db)" >&2
        exit 1
    fi

    echo "Searching NCBI \$db_name"
    blastn -query "$contigs" -db "$db/\$db_name" -outfmt '6 qseqid staxids bitscore std' \
        -max_target_seqs 1 -max_hsps 1 -evalue ${evalue} \
        -num_threads ${task.cpus} -out ${prefix}_nt.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blastn: \$(blastn -version 2>&1 | grep blastn | sed 's/^.*blastn: //; s/Using.*\$//')
    END_VERSIONS
    """
}
