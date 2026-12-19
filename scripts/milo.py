"""A compact re-implementation of Milo (Dann et al., Nat Biotech 2022) in numpy.

1. neighbourhoods: refined sampling of index cells on a kNN graph of a latent space
   (each sampled cell is replaced by the cell nearest the median of its neighbours' positions);
   a neighbourhood is the index cell plus its k nearest neighbours.
2. counts: cells of each sample in each neighbourhood.
3. test: negative-binomial GLM per neighbourhood, offset log(cells per sample), dispersion
   estimated on a grid with empirical-Bayes shrinkage toward the common value (as edgeR's
   weighted likelihood does), likelihood-ratio test for one coefficient.
4. spatial FDR: weighted Benjamini-Hochberg with weight = 1 / (distance to the k-th neighbour
   of the index cell), Milo's 'k-distance' weighting.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.special import gammaln
from scipy.stats import chi2
from sklearn.neighbors import NearestNeighbors


def make_nhoods(latent, k=30, prop=0.1, seed=0):
    n = latent.shape[0]
    nn = NearestNeighbors(n_neighbors=k).fit(latent)
    dist, idx = nn.kneighbors(latent)  # includes self at position 0
    rng = np.random.default_rng(seed)
    sampled = rng.choice(n, int(prop * n), replace=False)
    refined = []
    for s in sampled:
        nb = idx[s]
        med = np.median(latent[nb], axis=0)
        refined.append(nb[np.argmin(((latent[nb] - med) ** 2).sum(1))])
    index_cells = np.unique(refined)
    rows = np.repeat(np.arange(len(index_cells)), k)
    cols = idx[index_cells].ravel()
    nh = sp.csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(index_cells), n))
    kth = dist[index_cells, -1]
    return nh, index_cells, kth


def count_nhoods(nh, samples):
    s = pd.Categorical(samples)
    onehot = sp.csr_matrix((np.ones(len(s)), (np.arange(len(s)), s.codes)), shape=(len(s), len(s.categories)))
    counts = (nh @ onehot).toarray()
    return pd.DataFrame(counts, columns=s.categories)


def _nb_ll(y, mu, alpha):
    r = 1.0 / alpha
    return (gammaln(y + r) - gammaln(r) - gammaln(y + 1) + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu)))


def _fit_nb_batch(Y, X, offset, alpha, n_iter=50):
    """IRLS for many responses at once. Y: (G, n), X: (n, p), offset: (n,), alpha: (G,)."""
    G, n = Y.shape
    p = X.shape[1]
    beta = np.zeros((G, p))
    beta[:, 0] = np.log((Y.sum(1) + 0.5) / np.exp(offset).sum())
    for _ in range(n_iter):
        eta = beta @ X.T + offset
        mu = np.exp(np.clip(eta, -30, 30))
        w = mu / (1 + alpha[:, None] * mu)
        z = eta - offset + (Y - mu) / mu
        XtW = X.T[None, :, :] * w[:, None, :]  # (G, p, n)
        A = XtW @ X + 1e-8 * np.eye(p)
        b = (XtW @ z[:, :, None])[:, :, 0]
        new = np.linalg.solve(A, b[:, :, None])[:, :, 0]
        if np.max(np.abs(new - beta)) < 1e-7:
            beta = new
            break
        beta = new
    mu = np.exp(np.clip(beta @ X.T + offset, -30, 30))
    ll = _nb_ll(Y, mu, alpha[:, None]).sum(1)
    return beta, ll


def test_nhoods(counts, design, coef, prior_df=10.0):
    """counts: nhoods x samples DataFrame. design: samples x covariates DataFrame (numeric, with
    intercept) for the same samples. coef: column of design to test. Returns per-nhood logFC, p."""
    Y = counts[design.index].values.astype(float)
    X = design.values.astype(float)
    offset = np.log(Y.sum(0))  # cells per sample in the compartment, as Milo's library size
    keep = Y.sum(1) > 0
    Yk = Y[keep]
    G, n = Yk.shape
    p = X.shape[1]
    grid = np.exp(np.linspace(np.log(1e-3), np.log(10), 40))
    L = np.zeros((G, len(grid)))
    for j, a in enumerate(grid):
        _, L[:, j] = _fit_nb_batch(Yk, X, offset, np.full(G, a))
    common = grid[np.argmax(L.sum(0))]
    # empirical-Bayes shrinkage: weighted likelihood toward the common profile
    w0 = prior_df / max(n - p, 1)
    Lw = L + w0 * L.mean(0, keepdims=True)
    alpha = grid[np.argmax(Lw, axis=1)]
    beta_f, ll_f = _fit_nb_batch(Yk, X, offset, alpha)
    j = list(design.columns).index(coef)
    Xr = np.delete(X, j, axis=1)
    _, ll_r = _fit_nb_batch(Yk, Xr, offset, alpha)
    lr = np.clip(2 * (ll_f - ll_r), 0, None)
    out = pd.DataFrame(index=counts.index)
    out["logFC"] = np.nan
    out["PValue"] = np.nan
    out.loc[keep, "logFC"] = beta_f[:, j] / np.log(2)
    out.loc[keep, "PValue"] = chi2.sf(lr, 1)
    out["dispersion"] = np.nan
    out.loc[keep, "dispersion"] = alpha
    out.attrs["common_dispersion"] = common
    return out


def spatial_fdr(pvalues, kth_distance):
    p = np.asarray(pvalues, float)
    w = 1.0 / np.asarray(kth_distance, float)
    ok = np.isfinite(p)
    res = np.full(len(p), np.nan)
    pv, wv = p[ok], w[ok]
    o = np.argsort(pv)
    adj = wv.sum() * pv[o] / np.cumsum(wv[o])
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    tmp = np.empty_like(pv)
    tmp[o] = np.minimum(adj, 1)
    res[ok] = tmp
    return res


def annotate_nhoods(nh, labels):
    """Majority label of each neighbourhood and its purity."""
    lab = pd.Categorical(labels)
    onehot = sp.csr_matrix((np.ones(len(lab)), (np.arange(len(lab)), lab.codes)),
                           shape=(len(lab), len(lab.categories)))
    frac = (nh @ onehot).toarray()
    frac = frac / frac.sum(1, keepdims=True)
    return pd.DataFrame({"nhood_label": np.asarray(lab.categories)[frac.argmax(1)], "purity": frac.max(1)})
