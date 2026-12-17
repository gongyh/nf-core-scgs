#!/usr/bin/env python3
"""TaxVAMB-style variational binning from sequence composition and taxonomy."""

import argparse
import csv
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F
from torch.utils.data import DataLoader, TensorDataset
from vamb import hloss_misc, parsecontigs, taxonomy, taxvamb_encode, vambtools
from vamb.__main__ import ClusterOptions, FASTAPath, FastaOutput, cluster_and_write_files


class Posterior(nn.Module):
    """Map one or both modalities to the parameters of a latent Gaussian."""

    def __init__(self, width, latent_size):
        super().__init__()
        self.layers = nn.Sequential(
            nn.Linear(width, 256),
            nn.LeakyReLU(),
            nn.Linear(256, 256),
            nn.LeakyReLU(),
            nn.Linear(256, 2 * latent_size),
        )

    def forward(self, features):
        mean, logstd = self.layers(features).chunk(2, dim=1)
        return mean, logstd.clamp(-8, 4)


def sample(posterior):
    mean, logstd = posterior
    return mean + torch.randn_like(mean) * logstd.exp()


def decoder(latent_size, width):
    return nn.Sequential(
        nn.Linear(latent_size, 256),
        nn.LeakyReLU(),
        nn.Linear(256, 256),
        nn.LeakyReLU(),
        nn.Linear(256, width),
    )


def fit_latent(composition, targets, parents, device, epochs):
    latent_size = 32
    tnf = torch.from_numpy(vambtools.zscore(composition.matrix, axis=0))
    weights = (torch.from_numpy(composition.metadata.lengths).float().log() - 5).clamp(min=2)
    weights /= weights.mean()
    dataset = TensorDataset(tnf, torch.from_numpy(targets), weights)
    training = DataLoader(dataset, batch_size=256, shuffle=True)
    taxonomy_loss = taxvamb_encode.init_hier_loss(
        taxvamb_encode.DEFAULT_HIER_LOSS, hloss_misc.Hierarchy(parents)
    )
    label_loss = taxonomy_loss.loss_fn.to(device)

    n_tnf = tnf.shape[1]
    n_nodes = len(parents)
    sequence_encoder = Posterior(n_tnf, latent_size).to(device)
    taxonomy_encoder = Posterior(n_nodes, latent_size).to(device)
    joint_encoder = Posterior(n_tnf + n_nodes, latent_size).to(device)
    sequence_decoder = decoder(latent_size, n_tnf).to(device)
    taxonomy_decoder = decoder(latent_size, taxonomy_loss.n_labels).to(device)
    model = nn.ModuleList([sequence_encoder, taxonomy_encoder, joint_encoder, sequence_decoder, taxonomy_decoder])
    optimizer = torch.optim.Adam(model.parameters())
    for _ in range(epochs):
        for sequence, labels, batch_weights in training:
            sequence, labels, batch_weights = sequence.to(device), labels.to(device), batch_weights.to(device)
            encoded_labels = F.one_hot(labels, n_nodes).float()
            sequence_posterior = sequence_encoder(sequence)
            taxonomy_posterior = taxonomy_encoder(encoded_labels)
            joint = joint_encoder(torch.cat((sequence, encoded_labels), dim=1))
            joint_latent = sample(joint)
            tnf_loss = (sequence_decoder(joint_latent) - sequence).square().mean(dim=1)
            tnf_loss += (sequence_decoder(sample(sequence_posterior)) - sequence).square().mean(dim=1)
            reconstruction_loss = (tnf_loss * batch_weights).mean()
            reconstruction_loss += label_loss(taxonomy_decoder(joint_latent), encoded_labels)
            reconstruction_loss += label_loss(taxonomy_decoder(sample(taxonomy_posterior)), encoded_labels)
            agreement = taxvamb_encode.kld_gauss(*joint, *sequence_posterior)
            agreement += taxvamb_encode.kld_gauss(*joint, *taxonomy_posterior)
            prior_loss = sum(
                (mean.square() + (2 * logstd).exp() - 1 - 2 * logstd).mean() / 2
                for mean, logstd in (sequence_posterior, taxonomy_posterior)
            )
            loss = reconstruction_loss + (agreement + prior_loss) / 200
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()

    encoded = []
    joint_encoder.eval()
    with torch.inference_mode():
        for sequence, labels, _ in DataLoader(dataset, batch_size=256):
            encoded_labels = F.one_hot(labels, n_nodes).float()
            features = torch.cat((sequence, encoded_labels), dim=1).to(device)
            encoded.append(joint_encoder(features)[0].cpu().numpy())
    return np.concatenate(encoded)


def run(args):
    torch.manual_seed(0)
    torch.set_num_threads(args.threads)
    args.outdir.mkdir()
    with vambtools.Reader(args.fasta) as fasta:
        composition = parsecontigs.Composition.from_file(fasta, str(args.fasta), minlength=2000)
    composition.save(args.outdir / "composition.npz")
    if composition.nseqs < 2:
        return "too_few_contigs"

    observed = []
    for name, label in taxonomy.Taxonomy.parse_tax_file(args.taxonomy, False):
        ranks = [] if label.ranks == ["unknown"] else label.ranks
        # Anchor names to their full lineage so names reused under different
        # parents stay distinct in TaxVAMB's taxonomy graph.
        paths = [";".join(ranks[:level]) for level in range(1, len(ranks) + 1)]
        observed.append((name, taxonomy.ContigTaxonomy(paths, False)))
    labels = taxonomy.Taxonomy.from_observed(observed, composition.metadata, False).contig_taxonomies
    if not any(label is not None and label.ranks for label in labels):
        return "no_taxonomy"
    _, node_indices, parents = taxvamb_encode.make_graph(labels)
    targets = np.array(
        [node_indices[label.ranks[-1] if label is not None and label.ranks else "root"] for label in labels]
    )
    latent = fit_latent(composition, targets, parents, torch.device("cuda" if args.cuda else "cpu"), args.epochs)
    if not np.isfinite(latent).all():
        raise ValueError("TaxVAMB produced non-finite latent features")
    vambtools.write_npz(args.outdir / "latent.npz", latent)
    cluster_and_write_files(
        ClusterOptions(200, 20, None),
        vambtools.BinSplitter.inert_splitter(),
        latent,
        composition.metadata.identifiers,
        composition.metadata.lengths,
        seed=0,
        cuda=args.cuda,
        base_clusters_name=str(args.outdir / "vaevae_clusters"),
        fasta_output=FastaOutput(FASTAPath(args.fasta), args.outdir / "bins", 0),
        bin_prefix=None,
    )
    return "completed"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--taxonomy", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--epochs", type=int, default=300)
    parser.add_argument("--cuda", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or args.epochs < 1:
        parser.error("--threads and --epochs must be positive")
    status = run(args)
    with (args.outdir / "status.tsv").open("w", newline="") as report:
        writer = csv.writer(report, delimiter="\t", lineterminator="\n")
        writer.writerow(["status"])
        writer.writerow([status])
    print(f"TaxVAMB status: {status}")


if __name__ == "__main__":
    main()
