nextflow.enable.types = true

process TNF_RPKM {
    tag "$meta.id"

    conda "${moduleDir}/dcvbin.yaml"
    container 'community.wave.seqera.io/library/dcvbin:933d4092ad6a07f0'

    input:
    tuple(meta: Map, fasta_file: Path, bam_files: List<Path>)

    output:
    record(meta: meta, tnf: file('tnf_and_rpkm/*tnf.npz'), rpkm: file('tnf_and_rpkm/*rpkm.npz', optional: true))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def bam_arg = bam_files ? "--bam_file ${MultiqcTable.quote(bam_files[0].name)}" : ''
    """

    mkdir -p tnf_and_rpkm
    python ${projectDir}/bin/dcvbin/myvae/mainfiles/calc_tnf_and_rpkm_2.py \
        -od tnf_and_rpkm \
        -fd "${fasta_file}" \
        ${bam_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dcvbin: 732ee4257f7da200994f4c105e9dacbc74242883
    END_VERSIONS
    """
}
