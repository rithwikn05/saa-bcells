"""Effect sizes with bootstrap 95% CIs, so small-n comparisons are reported as estimates,
not just p-values (the proposal's stated plan for n = 20 patients). Bootstraps are vectorized:
one (B x n) index draw per call."""
import numpy as np
import pandas as pd
from scipy import stats

RNG = np.random.default_rng(0)
B = 5000


def _ci(boot):
    boot = np.asarray(boot, float)
    boot = boot[np.isfinite(boot)]
    if len(boot) < 50:
        return np.nan, np.nan
    return tuple(np.percentile(boot, [2.5, 97.5]))


def hedges_g(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    if sp == 0:
        return np.nan
    j = 1 - 3 / (4 * (na + nb) - 9)
    return j * (a.mean() - b.mean()) / sp


def _boot_g(A, Bm):
    """Hedges g for each bootstrap row: A (B x na), Bm (B x nb)."""
    na, nb = A.shape[1], Bm.shape[1]
    sp = np.sqrt(((na - 1) * A.var(1, ddof=1) + (nb - 1) * Bm.var(1, ddof=1)) / (na + nb - 2))
    j = 1 - 3 / (4 * (na + nb) - 9)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(sp > 0, j * (A.mean(1) - Bm.mean(1)) / sp, np.nan)


def two_group(a, b, n_boot=B):
    """Difference in means (a - b), Hedges g, bootstrap CIs, Mann-Whitney p."""
    a = np.asarray(pd.Series(a, dtype=float).dropna(), float)
    b = np.asarray(pd.Series(b, dtype=float).dropna(), float)
    out = dict(n_a=len(a), n_b=len(b), mean_a=a.mean() if len(a) else np.nan,
               mean_b=b.mean() if len(b) else np.nan)
    if len(a) < 2 or len(b) < 2:
        return out
    A = a[RNG.integers(0, len(a), (n_boot, len(a)))]
    Bm = b[RNG.integers(0, len(b), (n_boot, len(b)))]
    bd = A.mean(1) - Bm.mean(1)
    bg = _boot_g(A, Bm)
    try:
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
    except ValueError:
        p = np.nan
    out.update(diff=a.mean() - b.mean(), diff_lo=_ci(bd)[0], diff_hi=_ci(bd)[1], hedges_g=hedges_g(a, b),
               g_lo=_ci(bg)[0], g_hi=_ci(bg)[1], p_mannwhitney=p)
    return out


def paired(before, after, n_boot=B):
    """Mean paired change (after - before) with bootstrap CI and Wilcoxon signed-rank p."""
    d = (pd.Series(after, dtype=float) - pd.Series(before, dtype=float)).dropna().values
    out = dict(n_pairs=len(d))
    if len(d) < 3:
        return out
    bd = d[RNG.integers(0, len(d), (n_boot, len(d)))].mean(1)
    lo, hi = _ci(bd)
    sd = d.std(ddof=1)
    try:
        p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    except ValueError:
        p = np.nan
    out.update(mean_change=d.mean(), change_lo=lo, change_hi=hi, dz=d.mean() / sd if sd > 0 else np.nan,
               frac_increase=(d > 0).mean(), p_wilcoxon=p)
    return out


def spearman(x, y, n_boot=2000):
    df = pd.DataFrame({"x": x, "y": y}).dropna()
    out = dict(n=len(df))
    if len(df) < 5 or df.x.nunique() < 3 or df.y.nunique() < 3:
        return out
    rho, p = stats.spearmanr(df.x, df.y)
    idx = RNG.integers(0, len(df), (n_boot, len(df)))
    X, Y = df.x.values[idx], df.y.values[idx]
    br = []
    for xr, yr in zip(X, Y):  # ties need scipy's average ranks; n is small so this is cheap
        if len(np.unique(xr)) > 2 and len(np.unique(yr)) > 2:
            br.append(stats.spearmanr(xr, yr)[0])
    lo, hi = _ci(br)
    out.update(rho=rho, rho_lo=lo, rho_hi=hi, p_spearman=p)
    return out


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    o = np.argsort(pv)
    ranked = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty_like(pv)
    res[o] = np.minimum(ranked, 1)
    out[ok] = res
    return out
