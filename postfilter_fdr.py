import pandas as pd
import argparse
import json
from statsmodels.stats.multitest import multipletests


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--all-pairs', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--filtered-output', default=None)
    parser.add_argument('--stats', default='postfilter_stats.json')
    parser.add_argument('--min-E11', type=float, default=5.0)
    parser.add_argument('--q-thresh', type=float, default=0.05)
    parser.add_argument('--min-D', type=float, default=0.0)
    args = parser.parse_args()

    df = pd.read_csv(args.all_pairs, sep='\t')
    n_total = len(df)
    df = df[df['E11'] >= args.min_E11].copy()
    n_filt = len(df)
    if n_filt == 0:
        with open(args.stats, 'w', encoding='utf-8') as f:
            json.dump({'n_total': n_total, 'min_E11': float(args.min_E11), 'n_after_E11': 0},
                      f, ensure_ascii=False, indent=2)
        return

    _, qvals, _, _ = multipletests(df['p'].values, method='fdr_bh')
    df['q'] = qvals
    if args.filtered_output:
        df.to_csv(args.filtered_output, sep='\t', index=False, float_format='%.6g')

    candidates = df[(df['q'] < args.q_thresh) & (df['D'] > args.min_D)].sort_values('q')
    candidates.to_csv(args.output, sep='\t', index=False, float_format='%.6g')

    with open(args.stats, 'w', encoding='utf-8') as f:
        json.dump({
            'n_total': int(n_total),
            'min_E11': float(args.min_E11),
            'n_after_E11': int(n_filt),
            'min_q': float(df['q'].min()),
            'n_candidates': int(len(candidates)),
        }, f, ensure_ascii=False, indent=2)


if __name__ == '__main__':
    main()