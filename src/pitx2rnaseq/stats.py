from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def storey_pi1(pvalues: pd.Series | np.ndarray, lambdas: np.ndarray | None = None) -> float:
    """Estimate Storey's pi1 = 1 - pi0 from high-lambda p-value bins.

    This is a descriptive diagnostic for p-value distributions, not proof of
    the fraction of truly non-null independent genes.
    """
    p = pd.Series(pvalues).dropna().astype(float)
    p = p[(p >= 0) & (p <= 1)]
    if p.empty:
        return np.nan
    if lambdas is None:
        lambdas = np.arange(0.5, 0.96, 0.05)
    pi0_vals = [(p.gt(lam).mean() / (1 - lam)) for lam in lambdas]
    pi0 = float(np.median(pi0_vals))
    pi0 = min(max(pi0, 0.0), 1.0)
    return 1.0 - pi0


def linear_slope(x: pd.Series, y: pd.Series) -> float:
    valid = x.notna() & y.notna() & np.isfinite(x) & np.isfinite(y)
    if valid.sum() < 3:
        return np.nan
    return float(np.polyfit(x.loc[valid].astype(float), y.loc[valid].astype(float), deg=1)[0])


def correlation_summary(x: pd.Series, y: pd.Series) -> dict[str, float]:
    valid = x.notna() & y.notna() & np.isfinite(x) & np.isfinite(y)
    if valid.sum() < 3:
        return {"n": int(valid.sum()), "pearson_r": np.nan, "spearman_rho": np.nan, "slope": np.nan}
    xv = x.loc[valid].astype(float)
    yv = y.loc[valid].astype(float)
    return {
        "n": int(valid.sum()),
        "pearson_r": float(stats.pearsonr(xv, yv).statistic),
        "spearman_rho": float(stats.spearmanr(xv, yv).statistic),
        "slope": linear_slope(xv, yv),
    }


def directional_concordance(x: pd.Series, y: pd.Series) -> dict[str, float]:
    valid = x.notna() & y.notna() & (x != 0) & (y != 0)
    if valid.sum() == 0:
        return {"n": 0, "same_direction": 0, "fraction": np.nan, "binomial_p": np.nan}
    same = (np.sign(x.loc[valid]) == np.sign(y.loc[valid])).sum()
    n = valid.sum()
    try:
        p = stats.binomtest(int(same), int(n), p=0.5, alternative="greater").pvalue
    except AttributeError:
        p = stats.binom_test(int(same), int(n), p=0.5, alternative="greater")
    return {"n": int(n), "same_direction": int(same), "fraction": float(same / n), "binomial_p": float(p)}
