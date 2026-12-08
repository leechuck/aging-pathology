"""Vectorised profile-ML linear mixed model, numerically matching the corrected
GEMMA analysis (explicit whitening; Var = vg*Kc + ve*D; intercept; LRT on 1 df).

All partitions of one chromosome x trait are fitted together. Per partition the
model has two fixed effects (intercept, partition dosage), so the GLS solution is
closed-form given the variance ratio delta = vg/ve.
"""
import numpy as np
from scipy.stats import chi2

GRID = np.logspace(-5, 5, 100)
LOG_LO, LOG_HI = np.log(1e-5), np.log(1e5)


def setup(K, w):
    """Whitening + eigen-rotation shared by all partitions of a trait/chromosome."""
    n = len(w)
    H = np.eye(n) - 1.0 / n
    Kc = H @ K @ H; Kc = (Kc + Kc.T) / 2
    s = np.sqrt(np.asarray(w, float))
    lam, U = np.linalg.eigh(Kc / s[:, None] / s[None, :])
    lam[lam < 1e-10] = 0.0
    R = U.T / s[None, :]          # rotate(whiten(v)) = R @ v
    return dict(lam=lam, R=R, n=n, Kc=Kc, s=s)


def _ll(rss, logdet, n):
    return -0.5 * n * (np.log(2 * np.pi * rss / n) + 1) - 0.5 * logdet


def null_fit(S, y):
    """Profile ML of intercept-only model; returns (loglik, delta)."""
    lam, R, n = S['lam'], S['R'], S['n']
    x, t = R @ np.ones(n), R @ y

    def ll(dl):
        h = dl * lam + 1
        a, b, c = (x * x / h).sum(), (x * t / h).sum(), (t * t / h).sum()
        return _ll(c - b * b / a, np.log(h).sum(), n)
    vals = np.array([ll(d) for d in GRID])
    i = int(vals.argmax())
    lo, hi = np.log(GRID[max(i - 1, 0)]), np.log(GRID[min(i + 1, len(GRID) - 1)])
    gr = (np.sqrt(5) - 1) / 2
    for _ in range(60):
        m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if ll(np.exp(m1)) > ll(np.exp(m2)):
            hi = m2
        else:
            lo = m1
    d = np.exp((lo + hi) / 2)
    best = ll(d)
    return (best, d) if best >= vals[i] else (vals[i], GRID[i])


def _alt_ll_at(lam, x, G, T, dl):
    """Alt loglik for partitions G (P x n rotated), traits T (n,) or matched (P x n), deltas dl (P,)."""
    h = dl[:, None] * lam[None, :] + 1           # P x n
    hi = 1 / h
    Sxx = (x * x * hi).sum(1); Sxg = (x * G * hi).sum(1); Sgg = (G * G * hi).sum(1)
    Sxy = (x * T * hi).sum(1); Sgy = (G * T * hi).sum(1); Syy = (T * T * hi).sum(1)
    det = Sxx * Sgg - Sxg ** 2
    rss = Syy - (Sgg * Sxy ** 2 - 2 * Sxg * Sxy * Sgy + Sxx * Sgy ** 2) / det
    return _ll(np.maximum(rss, 1e-300), np.log(h).sum(1), len(lam))


def alt_scan(S, y, Graw, refine=True, iters=40):
    """Alt loglik for every partition (rows of Graw, raw dosages)."""
    lam, R, n = S['lam'], S['R'], S['n']
    x = R @ np.ones(n); t = R @ y; G = Graw @ R.T     # P x n
    Hinv = 1 / (GRID[:, None] * lam[None, :] + 1)     # D x n
    logdet = np.log(1 / Hinv).sum(1)                   # D
    Sxx = Hinv @ (x * x); Sxy = Hinv @ (x * t); Syy = Hinv @ (t * t)   # D
    Sxg = Hinv @ (G * x).T; Sgg = Hinv @ (G * G).T; Sgy = Hinv @ (G * t).T  # D x P
    det = Sxx[:, None] * Sgg - Sxg ** 2
    rss = Syy[:, None] - (Sgg * Sxy[:, None] ** 2 - 2 * Sxg * Sxy[:, None] * Sgy + Sxx[:, None] * Sgy ** 2) / det
    ll = _ll(np.maximum(rss, 1e-300), logdet[:, None], n)    # D x P
    i = ll.argmax(0); best = ll[i, np.arange(len(i))]
    if not refine:
        return best
    lo = np.log(GRID[np.maximum(i - 1, 0)]); hi = np.log(GRID[np.minimum(i + 1, len(GRID) - 1)])
    gr = (np.sqrt(5) - 1) / 2
    T = np.broadcast_to(t, G.shape)
    for _ in range(iters):
        m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        f1 = _alt_ll_at(lam, x, G, T, np.exp(m1)); f2 = _alt_ll_at(lam, x, G, T, np.exp(m2))
        left = f1 > f2
        hi = np.where(left, m2, hi); lo = np.where(left, lo, m1)
    f = _alt_ll_at(lam, x, G, T, np.exp((lo + hi) / 2))
    return np.maximum(best, f)


def p_lrt(l1, l0):
    return chi2.sf(np.maximum(2 * (l1 - l0), 0), 1)


def scan(K, w, y, Graw):
    S = setup(K, w)
    l0, d0 = null_fit(S, y)
    l1 = alt_scan(S, y, Graw)
    return p_lrt(l1, l0), l0, d0, S


def simulate_min_p(S, d0, Graw, B, rng, chunk=50, top=20, grid=None, draws=None):
    """Chromosome-minimum p for B null draws from N(0, d0*Kc + D).

    Grid statistic for all partitions; the `top` best per draw are refined, and
    the null model is refined per draw. Returns array (B,).
    """
    lam, R, n = S['lam'], S['R'], S['n']
    grid = np.logspace(-5, 5, 50) if grid is None else grid
    x = R @ np.ones(n); G = Graw @ R.T
    Hinv = 1 / (grid[:, None] * lam[None, :] + 1)
    logdet = np.log(1 / Hinv).sum(1)
    Sxx = Hinv @ (x * x)
    Sxg = Hinv @ (G * x).T; Sgg = Hinv @ (G * G).T
    det = Sxx[:, None] * Sgg - Sxg ** 2
    # Whitened-rotated null draws: t ~ N(0, diag(d0*lam + 1)); x part handled by GLS.
    B = B if draws is None else len(draws)
    out = np.empty(B)
    for b0 in range(0, B, chunk):
        nb = min(chunk, B - b0)
        if draws is None:
            T = rng.standard_normal((nb, n)) * np.sqrt(d0 * lam + 1)[None, :]   # nb x n
        else:
            T = draws[b0:b0 + nb] @ R.T                                       # raw y -> rotated
        Sxy = (Hinv * x[None, :]) @ T.T            # D x nb
        Syy = Hinv @ (T * T).T                     # D x nb
        best = np.full((nb, G.shape[0]), -np.inf)
        for di in range(len(grid)):
            Sgy = (G * Hinv[di][None, :]) @ T.T    # P x nb
            rss = Syy[di][None, :] - (Sgg[di][:, None] * Sxy[di][None, :] ** 2
                                      - 2 * Sxg[di][:, None] * Sxy[di][None, :] * Sgy
                                      + Sxx[di] * Sgy ** 2) / det[di][:, None]
            ll = _ll(np.maximum(rss, 1e-300), logdet[di], n).T   # nb x P
            np.maximum(best, ll, out=best)
        for j in range(nb):
            t = T[j]
            # null loglik (rotated space: y = R^-1 t is not needed; use t directly)
            l0, _ = _null_rot(lam, x, t)
            idx = np.argpartition(-best[j], min(top, len(best[j]) - 1))[:top]
            l1 = max(best[j].max(), _refine_rot(lam, x, G[idx], t).max())
            out[b0 + j] = p_lrt(l1, l0)
    return out


def _null_rot(lam, x, t):
    n = len(lam)

    def ll(dl):
        h = dl * lam + 1
        a, b, c = (x * x / h).sum(), (x * t / h).sum(), (t * t / h).sum()
        return _ll(c - b * b / a, np.log(h).sum(), n)
    vals = np.array([ll(d) for d in GRID]); i = int(vals.argmax())
    lo, hi = np.log(GRID[max(i - 1, 0)]), np.log(GRID[min(i + 1, len(GRID) - 1)])
    gr = (np.sqrt(5) - 1) / 2
    for _ in range(40):
        m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if ll(np.exp(m1)) > ll(np.exp(m2)):
            hi = m2
        else:
            lo = m1
    return max(vals[i], ll(np.exp((lo + hi) / 2))), None


def _refine_rot(lam, x, G, t, iters=40):
    D = len(GRID)
    T = np.broadcast_to(t, G.shape)
    grid = np.array([_alt_ll_at(lam, x, G, T, np.full(len(G), d)) for d in GRID])  # D x P
    i = grid.argmax(0); best = grid[i, np.arange(len(i))]
    lo = np.log(GRID[np.maximum(i - 1, 0)]); hi = np.log(GRID[np.minimum(i + 1, D - 1)])
    gr = (np.sqrt(5) - 1) / 2
    for _ in range(iters):
        m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        f1 = _alt_ll_at(lam, x, G, T, np.exp(m1)); f2 = _alt_ll_at(lam, x, G, T, np.exp(m2))
        left = f1 > f2
        hi = np.where(left, m2, hi); lo = np.where(left, lo, m1)
    return np.maximum(best, _alt_ll_at(lam, x, G, T, np.exp((lo + hi) / 2)))


def null_params(S, y, d0):
    """GLS mean and residual scale ve at delta d0 (Var = ve*(d0*Kw + I) in whitened space)."""
    lam, R, n = S['lam'], S['R'], S['n']
    x, t = R @ np.ones(n), R @ y
    h = d0 * lam + 1
    mu = (x * t / h).sum() / (x * x / h).sum()
    ve = (((t - mu * x) ** 2) / h).sum() / n
    return mu, ve
