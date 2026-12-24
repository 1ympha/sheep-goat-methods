"""Embed an existing sample-by-PC matrix, with up to 50 PCs."""
import argparse
from pathlib import Path

import pandas as pd
import umap

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("pcs", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
pcs = pd.read_table(args.pcs, header=None).to_numpy(dtype=float)
args.out.mkdir()
for dimensions in (2, 3):
    embedding = umap.UMAP(n_components=dimensions).fit_transform(pcs[:, :50])
    pd.DataFrame(embedding).to_csv(args.out / f"umap_{dimensions}d.tsv", sep="\t",
                                   index=False, header=False)
