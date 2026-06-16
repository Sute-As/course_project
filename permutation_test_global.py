import argparse
import numpy as np
from scipy.stats import hypergeom


def fisher_less(O11, N, Ki, Kj):
    return hypergeom.cdf(O11, N, Kj, Ki)


def build_eligible_pairs(K, chroms, n_ind, min_E11, block=512):
    n = len(K)
    ii_list, jj_list = [], []
    for i0 in range(0, n, block):
        i1 = min(i0 + block, n)
        Ki = K[i0:i1][:, None]
        ci = chroms[i0:i1][:, None]
        for j0 in range(i0, n, block):
            j1 = min(j0 + block, n)
            Kj = K[j0:j1][None, :]
            cj = chroms[j0:j1][None, :]
            E11 = (Ki * Kj) / n_ind
            gi = np.arange(i0, i1)[:, None]
            gj = np.arange(j0, j1)[None, :]
            valid = (gi < gj) & (ci != cj) & (E11 >= min_E11)
            if valid.any():
                vi, vj = np.where(valid)
                ii_list.append(i0 + vi)
                jj_list.append(j0 + vj)
    ii = np.concatenate(ii_list).astype(np.int32)
    jj = np.concatenate(jj_list).astype(np.int32)
    return ii, jj


def count_passing(O11_full, ii, jj, Ki, Kj, E11, n_ind, p_thr, D_thr):
    O11 = O11_full[ii, jj]
    mask = O11 < (1.0 - D_thr) * E11
    if not mask.any():
        return 0
    p = fisher_less(O11[mask], n_ind, Ki[mask], Kj[mask])
    return int((p < p_thr).sum())


def permute_matrix(M, rng):
    rand = rng.random(M.shape, dtype=np.float32)
    perm_idx = np.argsort(rand, axis=0)
    return np.take_along_axis(M, perm_idx, axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--matrix', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--n-permutations', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--p-thresh', type=float, default=1e-4)
    ap.add_argument('--D-thresh', type=float, default=0.5)
    ap.add_argument('--min-E11', type=float, default=5.0)
    args = ap.parse_args()

    d = np.load(args.matrix, allow_pickle=True)
    M = d['matrix'].astype(np.float32)
    chroms = d['gene_chroms'].astype(str)
    n_ind, n_genes = M.shape
    K = M.sum(axis=0).astype(np.int64)

    ii, jj = build_eligible_pairs(K, chroms, n_ind, args.min_E11)
    Ki, Kj = K[ii], K[jj]
    E11 = (Ki * Kj) / n_ind

    O11_full = np.empty((n_genes, n_genes), dtype=np.float32)
    np.matmul(M.T, M, out=O11_full)
    N_obs = count_passing(O11_full, ii, jj, Ki, Kj, E11, n_ind, args.p_thresh, args.D_thresh)

    rng = np.random.default_rng(args.seed)
    N_perm = np.zeros(args.n_permutations, dtype=np.int64)
    for b in range(args.n_permutations):
        Mp = permute_matrix(M, rng)
        np.matmul(Mp.T, Mp, out=O11_full)
        N_perm[b] = count_passing(O11_full, ii, jj, Ki, Kj, E11, n_ind, args.p_thresh, args.D_thresh)

    p_global = (np.sum(N_perm >= N_obs) + 1) / (args.n_permutations + 1)
    np.savez(args.output, N_perm=N_perm, N_obs=N_obs, p_global=p_global,
             params=np.array([args.p_thresh, args.D_thresh, args.min_E11]))


if __name__ == '__main__':
    main()