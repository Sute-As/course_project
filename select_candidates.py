import pandas as pd
import argparse
import json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--all-pairs', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--stats', default='select_stats.json')
    parser.add_argument('--max-p', type=float, default=1e-4)
    parser.add_argument('--min-D', type=float, default=0.5)
    parser.add_argument('--min-E11', type=float, default=5.0)
    args = parser.parse_args()

    df = pd.read_csv(args.all_pairs, sep='\t')
    sel = df[(df['p'] < args.max_p) & (df['D'] > args.min_D) & (df['E11'] >= args.min_E11)]
    sel = sel.sort_values('p')
    sel.to_csv(args.output, sep='\t', index=False, float_format='%.6g')

    with open(args.stats, 'w', encoding='utf-8') as f:
        json.dump({
            'max_p': args.max_p,
            'min_D': args.min_D,
            'min_E11': args.min_E11,
            'n_candidates': len(sel),
        }, f, ensure_ascii=False, indent=2)


if __name__ == '__main__':
    main()