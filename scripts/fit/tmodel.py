"""Fast transit model: batman (quadratic LD, circular orbit) evaluated once per call on a fine grid of time
from mid-transit, exposure-integrated exactly by a boxcar of the exposure length, then linearly interpolated
to the data. Exact for a strictly periodic (no TTV) transit."""
from pathlib import Path
import numpy as np, batman

G_CGS = 6.674e-8
DT_GRID_MIN = 0.4
HALF = 0.45
EXPS = (2.0, 10.0, 30.0)


def claret_prior(fn=Path(__file__).resolve().parents[2] / 'data/fit/claret2017_tableab_q.tsv'):
    """Mean TESS quadratic LD (LSM, PHOENIX q and r models) of Claret (2017) for Teff 3200-3300 K, logg 4.5-5.0, Z=0."""
    rows = []
    for l in Path(fn).read_text().splitlines():
        if l.startswith('#') or not l.strip() or l.startswith('recno') or l.startswith('-') or l.startswith(' \t'): continue
        p = l.split('\t')
        try:
            logg, teff, a, b = float(p[1]), float(p[2]), float(p[5]), float(p[6])
        except Exception:
            continue
        if 3200 <= teff <= 3300 and 4.5 <= logg <= 5.0: rows.append((a, b))
    rows = np.array(rows)
    return float(rows[:, 0].mean()), float(rows[:, 1].mean()), rows


def q_to_u(q1, q2):
    s = np.sqrt(q1); return 2 * s * q2, s * (1 - 2 * q2)


def u_to_q(u1, u2):
    q1 = (u1 + u2) ** 2; q2 = u1 / (2 * (u1 + u2)); return q1, q2


def aR_from_rho(rho_cgs, P_d):
    return (G_CGS * rho_cgs * (P_d * 86400.) ** 2 / (3 * np.pi)) ** (1 / 3)


def durations(P, k, aR, b):
    inc = np.arccos(np.clip(b / aR, -1, 1)); si = np.sin(inc)
    a14 = np.sqrt(np.clip((1 + k) ** 2 - b ** 2, 0, None)) / (aR * si)
    a23 = np.sqrt(np.clip((1 - k) ** 2 - b ** 2, 0, None)) / (aR * si)
    T14 = P / np.pi * np.arcsin(np.clip(a14, 0, 1))
    T23 = P / np.pi * np.arcsin(np.clip(a23, 0, 1))
    return T14, T23, np.degrees(inc)


class GridLC:
    def __init__(self):
        self.tg = np.arange(-HALF, HALF + 1e-12, DT_GRID_MIN / 1440.)
        p = batman.TransitParams()
        p.t0 = 0.; p.per = 4.; p.rp = 0.03; p.a = 15.; p.inc = 89.; p.ecc = 0.; p.w = 90.
        p.limb_dark = 'quadratic'; p.u = [0.15, 0.48]
        self.p = p
        self.m = batman.TransitModel(p, self.tg)
        self.n = {e: int(round(e / DT_GRID_MIN)) | 1 for e in EXPS}   # odd boxcar lengths (5, 25, 75)

    def curves(self, P, k, aR, inc_deg, u1, u2):
        p = self.p; p.per = P; p.rp = k; p.a = aR; p.inc = inc_deg; p.u = [u1, u2]
        lc = self.m.light_curve(p)
        out = {}
        for e, n in self.n.items():
            c = np.concatenate([[0.], np.cumsum(np.concatenate([np.ones(n // 2) * lc[0], lc, np.ones(n // 2) * lc[-1]]))])
            out[e] = (c[n:] - c[:-n]) / n
        out[0.0] = lc
        return out

    def curve1(self, P, k, aR, inc_deg, u1, u2, e):
        p = self.p; p.per = P; p.rp = k; p.a = aR; p.inc = inc_deg; p.u = [u1, u2]
        lc = self.m.light_curve(p)
        n = self.n[e]
        c = np.concatenate([[0.], np.cumsum(np.concatenate([np.ones(n // 2) * lc[0], lc, np.ones(n // 2) * lc[-1]]))])
        return (c[n:] - c[:-n]) / n

    def eval_fast(self, dt, groups, P, k, aR, inc_deg, u1, u2):
        """groups: {exposure: index array}; direct linear interpolation on the uniform grid."""
        out = np.ones_like(dt); h = DT_GRID_MIN / 1440.; ng = len(self.tg)
        for e, idx in groups.items():
            cv = self.curve1(P, k, aR, inc_deg, u1, u2, float(e))
            x = (dt[idx] + HALF) / h
            i = np.floor(x).astype(np.int64)
            ok = (i >= 0) & (i < ng - 1)
            i = np.clip(i, 0, ng - 2); fr = x - i
            v = cv[i] * (1 - fr) + cv[i + 1] * fr
            out[idx] = np.where(ok, v, 1.0)
        return out

    def eval(self, dt, expo, P, k, aR, inc_deg, u1, u2):
        """dt: time from mid-transit [d]; expo: array of exposure lengths (min) in EXPS."""
        cv = self.curves(P, k, aR, inc_deg, u1, u2)
        out = np.ones_like(dt)
        for e in np.unique(expo):
            m = expo == e
            out[m] = np.interp(dt[m], self.tg, cv[float(e)], left=1.0, right=1.0)
        return out
