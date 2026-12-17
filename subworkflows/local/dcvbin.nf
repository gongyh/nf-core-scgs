include { TNF_RPKM } from '../../modules/local/dcvbin/extract_tnf_rpkm_feature/main'
include { CONTIG_EMBEDDING } from '../../modules/local/dcvbin/extract_fpf_feature/main'
include { FEATURE_FUSION } from '../../modules/local/dcvbin/feature_fusion_vae/main'
include { CONTIG_KMER } from '../../modules/local/dcvbin/extract_kmer_feature/main'
include { MARKER_NCLUSTERS } from '../../modules/local/dcvbin/nclusters_marker/main'
include { DCVBIN_BIN } from '../../modules/local/dcvbin/clustering_bins/main'

workflow DCVBIN {
    take:
    contigs_fasta // contigs >= 2 kb
    sorted_bam
    use_coverage

    main:
    ch_published = channel.empty()
    // contig features from DNABERT-S
    ch_contigs_fasta = contigs_fasta.map { meta, fasta ->
        tuple(meta, fasta)
    }
    ch_embedding_input = ch_contigs_fasta.map { meta, fasta ->
        tuple(meta, fasta, file(params.DNABERTS_dir, type: 'dir'))
    }
    contig_embedding = CONTIG_EMBEDDING(ch_embedding_input)
    ch_published = ch_published.mix(contig_embedding.map { result ->
        [destination: use_coverage ? 'dcvbin_embeddings' : "dcvbin/${result.meta.id}/embeddings", files: result]
    })

    // TNF & RPKM
    ch_tnf_rpkm_input = use_coverage
        ? ch_contigs_fasta.combine(sorted_bam).map { meta, fasta, bam -> tuple(meta, fasta, [bam]) }
        : ch_contigs_fasta.map { meta, fasta -> tuple(meta, fasta, [] as List<Path>) }
    tnf_rpkm = TNF_RPKM(ch_tnf_rpkm_input)
    ch_published = ch_published.mix(tnf_rpkm.map { result ->
        [destination: use_coverage ? "dcvbin_tnf_rpkm/${result.meta.id}" : "dcvbin/${result.meta.id}/tnf", files: result]
    })

    // VAE feature fusion
    ch_composition = tnf_rpkm.map { result ->
        tuple(result.meta, result.tnf, use_coverage ? [result.rpkm] : [] as List<Path>)
    }
    ch_feature_fusion_input = contig_embedding.map { result -> tuple(result.meta, result.fpf) }
        .join(ch_composition, failOnMismatch: true)
        .map { meta, fpf, tnf, rpkm -> tuple(meta, fpf, tnf, rpkm) }
    feature_fusion = FEATURE_FUSION(ch_feature_fusion_input)
    ch_published = ch_published.mix(feature_fusion.map { result ->
        [destination: use_coverage ? "dcvbin_vae/${result.meta.id}" : "dcvbin/${result.meta.id}/vae", files: result]
    })

    // k-mer feature
    contig_kmer = CONTIG_KMER(ch_contigs_fasta)
    ch_published = ch_published.mix(contig_kmer.map { result ->
        [destination: use_coverage ? 'dcvbin_kmer' : "dcvbin/${result.meta.id}/kmer", files: result]
    })

    // Initial number of clusters by marker genes
    ch_marker_input = contig_kmer
        .map { result -> tuple(result.meta, result.kmer) }
        .join(ch_contigs_fasta, failOnMismatch: true)
        .map { meta, kmer, fasta -> tuple(meta, kmer, fasta) }
    marker_nclusters = MARKER_NCLUSTERS(ch_marker_input)
    ch_published = ch_published.mix(marker_nclusters.map { result ->
        [destination: use_coverage ? 'dcvbin_marker' : "dcvbin/${result.meta.id}/marker", files: result]
    })

    // binning
    ch_binning_input = feature_fusion
        .map { result -> tuple(result.meta, result.features) }
        .join(marker_nclusters.map { result -> tuple(result.meta, result.marker_cv) }, failOnMismatch: true)
        .join(ch_contigs_fasta, failOnMismatch: true)
        .map { meta, features, cluster_value, fasta -> tuple(meta, features, cluster_value, fasta) }
    dcvbin_bin = DCVBIN_BIN(ch_binning_input)
    ch_published = ch_published.mix(dcvbin_bin.map { result ->
        [destination: use_coverage ? 'dcvbin_bins' : "dcvbin/${result.meta.id}", files: result]
    })

    emit:
    bins_dir = dcvbin_bin.map { result -> tuple(result.meta, result.bins_dir) }
    label_file = dcvbin_bin.map { result -> tuple(result.meta, result.label_file) }
    scaffolds2bin = dcvbin_bin.map { result -> tuple(result.meta, result.scaffolds2bin) }
    mqc_tsv = dcvbin_bin.map { result -> tuple(result.meta, result.mqc_tsv) }
    published = ch_published
}
