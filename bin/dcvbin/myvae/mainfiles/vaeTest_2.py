import argparse

import numpy as np
import torch

from myencode import VAE, make_dataloader


parser = argparse.ArgumentParser(description="Fuse DCVBin features with a variational autoencoder")
parser.add_argument("-dd", "--fpf_file", required=True)
parser.add_argument("-td", "--tnf_file", required=True)
parser.add_argument("-rd", "--rpkm_file", help="Optional coverage matrix")
parser.add_argument("-vd", "--vaef_file", required=True)
args = parser.parse_args()

fpf = np.load(args.fpf_file)
with np.load(args.tnf_file) as tnf_file:
    tnf = tnf_file["matrix"]
    lengths = tnf_file["lengths"]

rpkm = None
if args.rpkm_file:
    with np.load(args.rpkm_file) as rpkm_file:
        rpkm = rpkm_file["matrix"]

use_cuda = torch.cuda.is_available()
vae = VAE(nsamples=0 if rpkm is None else 1, cuda=use_cuda)
if rpkm is None and len(tnf) == len(fpf) == len(lengths) == 1:
    # There is no training or clustering decision to make for one contig.
    latent = np.zeros((1, vae.nlatent), dtype=np.float32)
else:
    dataloader = make_dataloader(rpkm, tnf, fpf, lengths, cuda=use_cuda)
    vae.trainmodel(dataloader)
    latent = vae.encode(dataloader)

np.save(args.vaef_file, latent)
print(latent.shape)
