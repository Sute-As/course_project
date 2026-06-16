import pandas as pd
import numpy as np
import argparse

WIN = 1000
COVERAGE_THRESHOLD = 0.5


def load_genes(bed_path):
    df = pd.read_csv(bed_path, sep='\t', header=None,
                     names=['chrom', 'start', 'end', 'gene'],
                     dtype={'chrom': str})
    df['chrom'] = df['chrom'].str.replace('^chr', '', regex=True)
    df = df[df['chrom'].isin([str(i) for i in range(1, 23)])].copy()
    df = df.groupby(['chrom', 'gene'], as_index=False).agg(
        start=('start', 'min'), end=('end', 'max'))
    df['length'] = df['end'] - df['start']
    df = df[['chrom', 'start', 'end', 'gene', 'length']]
    return df.sort_values(['chrom', 'start']).reset_index(drop=True)


def load_coverage_bed(path):
    return pd.read_csv(path, sep='\t', header=None,
                       names=['chrom', 'start', 'end', 'nvar',
                              'pos_in_mask', 'win_len', 'coverage'],
                       dtype={'chrom': str})


def load_segments(em_tsv_path):
    df = pd.read_csv(em_tsv_path, sep='\t', dtype={'Sample': str, 'CHROM': str})
    df['individual'] = df['Sample'].str.replace(r'_[12]$', '', regex=True)
    return df


def compute_callable_bp_per_gene(g_starts, g_ends, pos_in_mask, callable_win,
                                 n_windows, win=WIN):
    n_genes = len(g_starts)
    callable_bp = np.zeros(n_genes, dtype=np.float64)

    for i in range(n_genes):
        s, e = g_starts[i], g_ends[i]
        first_w = s // win
        last_w = (e - 1) // win
        if first_w >= n_windows:
            continue
        last_w = min(last_w, n_windows - 1)
        first_w = max(first_w, 0)

        if first_w == last_w:
            if callable_win[first_w]:
                frac = (e - s) / win
                callable_bp[i] = pos_in_mask[first_w] * frac
        else:
            total = 0.0
            if callable_win[first_w]:
                left_overlap = ((first_w + 1) * win) - s
                total += pos_in_mask[first_w] * (left_overlap / win)
            if last_w > first_w + 1:
                mid_callable_pim = np.where(
                    callable_win[first_w + 1:last_w],
                    pos_in_mask[first_w + 1:last_w],
                    0
                )
                total += mid_callable_pim.sum()
            if callable_win[last_w]:
                right_overlap = e - (last_w * win)
                total += pos_in_mask[last_w] * (right_overlap / win)
            callable_bp[i] = total

    return callable_bp


def build_chrom(individuals, genes_chr, cov_df, segments_chr,
                cov_thresh=COVERAGE_THRESHOLD):
    n_ind = len(individuals)
    n_genes = len(genes_chr)
    pos_in_mask = cov_df['pos_in_mask'].values.astype(np.int64)
    coverage = cov_df['coverage'].values.astype(np.float64)
    n_windows = len(coverage)
    callable_win = coverage >= cov_thresh
    g_starts = genes_chr['start'].values
    g_ends = genes_chr['end'].values
    g_lens = genes_chr['length'].values
    first_w = np.clip(g_starts // WIN, 0, n_windows - 1)
    last_w = np.clip((g_ends - 1) // WIN, 0, n_windows - 1)

    callable_bp = compute_callable_bp_per_gene(g_starts, g_ends,
                                               pos_in_mask, callable_win,
                                               n_windows)
    c_j = np.where(g_lens > 0, callable_bp / g_lens, 0.0)
    c_j = np.minimum(c_j, 1.0)

    M = np.zeros((n_ind, n_genes), dtype=np.uint8)
    ind_to_idx = {ind: i for i, ind in enumerate(individuals)}

    for ind, sub in segments_chr.groupby('individual'):
        if ind not in ind_to_idx:
            continue
        i = ind_to_idx[ind]
        seg_win = np.zeros(n_windows, dtype=bool)
        s_starts = sub['Start'].values
        s_ends = sub['End'].values
        for ss, se in zip(s_starts, s_ends):
            w0 = ss // WIN
            w1 = (se - 1) // WIN
            if w0 >= n_windows:
                continue
            w1 = min(w1, n_windows - 1)
            w0 = max(w0, 0)
            seg_win[w0:w1 + 1] = True
        hit_win = seg_win & callable_win
        hit_prefix = np.concatenate([[0], np.cumsum(hit_win.astype(np.int64))])
        hits_in_gene = hit_prefix[last_w + 1] - hit_prefix[first_w]
        M[i, :] = (hits_in_gene > 0).astype(np.uint8)

    return M, c_j


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--genes', required=True)
    parser.add_argument('--coverage-pattern', required=True)
    parser.add_argument('--segments-pattern', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--min-callable-frac', type=float, default=0.5)
    parser.add_argument('--min-introgr-freq', type=float, default=0.01)
    parser.add_argument('--coverage-thresh', type=float, default=0.5)
    parser.add_argument('--chroms', default='1-22')
    args = parser.parse_args()

    if '-' in args.chroms:
        a, b = args.chroms.split('-')
        chroms = [str(i) for i in range(int(a), int(b) + 1)]
    else:
        chroms = args.chroms.split(',')

    all_genes = load_genes(args.genes)
    sample_df = load_segments(args.segments_pattern.format(chroms[0]))
    individuals = sorted(sample_df['individual'].unique())

    gene_records = []
    matrix_blocks = []
    stat_chroms, stat_annot, stat_cj, stat_fj, stat_seg = [], [], [], [], []

    for chrom in chroms:
        genes_chr = all_genes[all_genes['chrom'] == chrom].reset_index(drop=True)
        if len(genes_chr) == 0:
            continue
        cov_df = load_coverage_bed(args.coverage_pattern.format(chrom))
        segments_chr = load_segments(args.segments_pattern.format(chrom))

        M, c_j = build_chrom(individuals, genes_chr, cov_df, segments_chr,
                             cov_thresh=args.coverage_thresh)

        genes_chr = genes_chr.copy()
        genes_chr['c_j'] = c_j
        f_j = M.mean(axis=0)
        genes_chr['f_j'] = f_j
        keep_call = c_j >= args.min_callable_frac
        keep = keep_call & (f_j >= args.min_introgr_freq)

        stat_chroms.append(chrom)
        stat_annot.append(len(genes_chr))
        stat_cj.append(int(keep_call.sum()))
        stat_fj.append(int(keep.sum()))
        stat_seg.append(len(segments_chr))

        gene_records.append(genes_chr[keep].reset_index(drop=True))
        matrix_blocks.append(M[:, keep])

    genes_final = pd.concat(gene_records, ignore_index=True)
    M_final = np.concatenate(matrix_blocks, axis=1)

    np.savez_compressed(
        args.output,
        matrix=M_final,
        individuals=np.array(individuals),
        gene_names=genes_final['gene'].values,
        gene_chroms=genes_final['chrom'].values,
        gene_starts=genes_final['start'].values,
        gene_ends=genes_final['end'].values,
        gene_c_j=genes_final['c_j'].values,
        gene_f_j=genes_final['f_j'].values,
        stat_chroms=np.array(stat_chroms),
        stat_annot=np.array(stat_annot),
        stat_after_cj=np.array(stat_cj),
        stat_after_fj=np.array(stat_fj),
        stat_segments=np.array(stat_seg),
    )
    print("Готово")


if __name__ == '__main__':
    main()