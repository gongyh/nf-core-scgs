nextflow.enable.types = true

process VG_CALL {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::vg=1.45.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/vg:1.45.0--h9ee0642_0':
        'biocontainers/vg:1.45.0--h9ee0642_0' }"

    input:
    tuple(meta: Map, gam: Path, vg: Path)

    output:
    record(call: file('*.calls.vcf'), mqc: file('scgs_vg_mqc.tsv'))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    vg augment -t ${task.cpus} ${vg} ${prefix}.gam -A ${prefix}.aug.gam > ${prefix}.aug.vg
    vg index -t ${task.cpus} ${prefix}.aug.vg -x ${prefix}.aug.xg
    vg pack -t ${task.cpus} -x ${prefix}.aug.xg -g ${prefix}.aug.gam -Q 5 -s 5 -o ${prefix}.aln_aug.pack
    vg call -t ${task.cpus} ${prefix}.aug.xg -k ${prefix}.aln_aug.pack > ${prefix}.calls.vcf

    ${MultiqcTable.header('scgs_vg', 'VG Variant Calls', 'Sample\tVCF records')}
    awk -v sample=${MultiqcTable.rowLabel(meta.id.toString())} 'NF && !/^#/ { records++ }
        END { printf "%s\\t%d\\n", sample, records }' "${prefix}.calls.vcf" >> scgs_vg_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vg: \$(echo \$(vg 2>&1 | head -n 1 | sed 's/vg: variation graph tool, version v//;s/ ".*"//' ))
    END_VERSIONS
    """
}
