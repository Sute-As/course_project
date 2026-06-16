import numpy as np
import pandas as pd
import argparse
import json
from scipy.stats import fisher_exact


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--matrix', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--stats', default='fisher_stats.json')
    args = parser.parse_args()

    d = np.load(args.matrix, allow_pickle=True)
    M = d['matrix'].astype(np.int64)
    gene_names = d['gene_names']
    gene_chroms = d['gene_chroms']
    n_ind, n_genes = M.shape
    K = M.sum(axis=0)

    records = []
    for i in range(n_genes):
        for j in range(i + 1, n_genes):
            if gene_chroms[i] == gene_chroms[j]:
                continue
            o11 = int((M[:, i] & M[:, j]).sum())
            k1, k2 = int(K[i]), int(K[j])
            table = [[o11, k1 - o11],
                     [k2 - o11, n_ind - k1 - k2 + o11]]
            _, p = fisher_exact(table, alternative='less')
            e11 = k1 * k2 / n_ind
            D = (e11 - o11) / e11 if e11 > 0 else 0.0
            records.append((gene_names[i], gene_chroms[i],
                            gene_names[j], gene_chroms[j],
                            o11, e11, D, p))

    df = pd.DataFrame(records, columns=['gene1', 'chrom1', 'gene2', 'chrom2',
                                        'O11', 'E11', 'D', 'p'])
    df.to_csv(args.output, sep='\t', index=False, float_format='%.6g')

    with open(args.stats, 'w', encoding='utf-8') as f:
        json.dump({'n_pairs': len(df), 'min_p': float(df['p'].min())},
                  f, ensure_ascii=False, indent=2)


if __name__ == '__main__':
    main()