"""WIS scoring and interval coverage (SPEC.md section 4).

quantiles_df is a long-format DataFrame for ONE forecast target with at
least columns {"quantile", "value"} (extra columns such as model/horizon are
ignored). It must contain the median and the alpha/2 and 1-alpha/2 quantiles
for the 11 WIS levels alpha in {0.02, 0.05, 0.10, ..., 0.50} (23 quantiles).

WIS (Bracher et al. 2021): with weights w0 = 1/2 (median) and wk = alpha_k/2,
    WIS = 1/(K + 1/2) * [ w0 |y - m| + sum_k wk * IS_alpha_k ]
where IS_alpha = (u - l) + (2/alpha)(l - y) 1{y < l} + (2/alpha)(y - u) 1{y > u}.

Exact additive decomposition (components sum to WIS):
    dispersion      = [ sum_k wk (u_k - l_k) ] / Z
    underprediction = [ w0 (m - y) 1{y < m} + sum_k wk (2/alpha)(l - y) 1{y<l} ] / Z
    overprediction  = [ w0 (y - m) 1{y > m} + sum_k wk (2/alpha)(y - u) 1{y>u} ] / Z
with Z = w0 + sum_k wk = 0.5 + 0.5*sum(alpha). The |y - m| median term is
split into under/over according to the sign of y - m.
"""

import numpy as np

ALPHAS = np.array(
    [0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
)


def _get_quantile(qdf, q):
    row = qdf.loc[np.isclose(qdf["quantile"].to_numpy(), q, atol=1e-9)]
    if len(row) == 0:
        raise KeyError(f"quantile {q} missing from quantiles_df")
    return float(row["value"].iloc[0])


def weighted_interval_score(quantiles_df, y):
    """WIS with dispersion/underprediction/overprediction decomposition."""
    y = float(y)
    m = _get_quantile(quantiles_df, 0.5)
    w0 = 0.5
    Z = w0 + float((ALPHAS / 2).sum())

    disp = 0.0
    under = w0 * max(m - y, 0.0)
    over = w0 * max(y - m, 0.0)
    for alpha in ALPHAS:
        lo = _get_quantile(quantiles_df, alpha / 2)
        hi = _get_quantile(quantiles_df, 1.0 - alpha / 2)
        wk = alpha / 2
        disp += wk * (hi - lo)
        if y < lo:
            under += wk * (2.0 / alpha) * (lo - y)
        if y > hi:
            over += wk * (2.0 / alpha) * (y - hi)

    disp /= Z
    under /= Z
    over /= Z
    return dict(wis=disp + under + over, dispersion=disp, under=under, over=over)


def interval_coverage(quantiles_df, y, level):
    """Empirical coverage indicator (0/1) of the central `level` interval."""
    alpha = 1.0 - level
    lo = _get_quantile(quantiles_df, alpha / 2)
    hi = _get_quantile(quantiles_df, 1.0 - alpha / 2)
    return float(lo <= float(y) <= hi)
