nextflow.enable.types = true

process FEATURE_FUSION {
    tag "$meta.id"
    label 'process_gpu'

    conda "${moduleDir}/dcvbin.yaml"
    container 'community.wave.seqera.io/library/dcvbin:70c1909c7e53478c'


    input:
    tuple(meta: Map, fpf_file: Path, tnf_file: Path, rpkm_files: List<Path>)

    output:
    record(meta: meta, features: file("${prefix}_vae_features.npy"))
    topic:
    file('versions.yml') >> 'versions'

    script:
    def rpkm_arg = rpkm_files ? "--rpkm_file ${MultiqcTable.quote(rpkm_files[0].name)}" : ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python ${projectDir}/bin/dcvbin/myvae/mainfiles/vaeTest_2.py \
        -dd "${fpf_file}" \
        -td "${tnf_file}" \
        ${rpkm_arg} \
        -vd "${prefix}_vae_features.npy"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dcvbin: 732ee4257f7da200994f4c105e9dacbc74242883
    END_VERSIONS
    """
}
