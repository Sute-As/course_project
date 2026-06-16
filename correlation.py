import argparse
import json
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--matrix', required=True)
    parser.add_argument('--candidates', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--stats', default='corr_stats.json')
    args = parser.parse_args()

    d = np.load(args.matrix, allow_pickle=True)
    M = d['matrix'].astype(np.float64)
    gene_names = d['gene_names']
    name_to_idx = {g: i for i, g in enumerate(gene_names)}

    cand = pd.read_csv(args.candidates, sep='\t')
    cand['i1'] = cand['gene1'].map(name_to_idx)
    cand['i2'] = cand['gene2'].map(name_to_idx)
    cand = cand.dropna(subset=['i1', 'i2']).reset_index(drop=True)
    cand['i1'] = cand['i1'].astype(int)
    cand['i2'] = cand['i2'].astype(int)

    r_vals = np.zeros(len(cand))
    for k, row in enumerate(cand.itertuples()):
        v1 = M[:, row.i1] - M[:, row.i1].mean()
        v2 = M[:, row.i2] - M[:, row.i2].mean()
        denom = np.sqrt((v1 ** 2).sum() * (v2 ** 2).sum())
        r_vals[k] = (v1 * v2).sum() / denom if denom > 0 else np.nan
    cand['r'] = r_vals
    cand['r_squared'] = r_vals ** 2

    cols = ['gene1', 'chrom1', 'gene2', 'chrom2', 'O11', 'E11', 'D', 'p', 'r', 'r_squared']
    out = cand[cols].sort_values('r').reset_index(drop=True)
    out.to_csv(args.output, sep='\t', index=False, float_format='%.6g')

    r = cand['r'].dropna()
    with open(args.stats, 'w', encoding='utf-8') as f:
        json.dump({
            'n_pairs': int(len(r)),
            'min_r': float(r.min()),
            'median_r': float(r.median()),
            'max_r': float(r.max()),
            'n_negative': int((r < 0).sum()),
        }, f, ensure_ascii=False, indent=2)


if __name__ == '__main__':
    main()