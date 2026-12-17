"""
hplc_tools.py - calculations for HPLC-UV / PDA data: spectrum similarity, peak purity,
a library of standard UV spectra, calibration (quantitation) and system suitability.
No Qt here, so it can be tested on its own.
"""
from __future__ import annotations

import json
import math
import os
import time
from dataclasses import asdict, dataclass, field

import numpy as np

import integration as integ

MIN_WL = 210.0          # spectra are compared from here up: below ~200 nm solvents absorb strongly


# =============================================================================
# spectra
def _common(wl_a, a, wl_b, b, lo=MIN_WL, hi=None):
    """Both spectra on a's wavelength grid, restricted to the overlap (and >= lo)."""
    wl_a = np.asarray(wl_a, float)
    wl_b = np.asarray(wl_b, float)
    hi = min(wl_a.max(), wl_b.max()) if hi is None else hi
    lo = max(lo, wl_a.min(), wl_b.min())
    m = (wl_a >= lo) & (wl_a <= hi)
    if m.sum() < 3:
        return None, None, None
    x = wl_a[m]
    return x, np.asarray(a, float)[m], np.interp(x, wl_b, np.asarray(b, float))


def similarity(wl_a, a, wl_b, b, lo=MIN_WL, hi=None):
    """Cosine similarity of two UV spectra (1 = identical shape, independent of concentration)."""
    x, u, v = _common(wl_a, a, wl_b, b, lo, hi)
    if x is None:
        return float("nan")
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu == 0 or nv == 0:
        return float("nan")
    return float(np.clip(np.dot(u, v) / (nu * nv), -1, 1))


def lambda_max(wl, a, lo=MIN_WL, n=3):
    """Wavelengths of the main absorbance maxima (most prominent first)."""
    from scipy.signal import find_peaks
    wl = np.asarray(wl, float)
    a = np.asarray(a, float)
    m = wl >= lo
    if m.sum() < 5:
        return []
    x, y = wl[m], a[m]
    rng = float(y.max() - y.min()) or 1.0
    pk, pr = find_peaks(y, prominence=0.03 * rng)
    order = np.argsort(pr["prominences"])[::-1][:n]
    out = [float(x[pk[k]]) for k in order]
    if not out and y.size:
        out = [float(x[int(np.argmax(y))])]
    return out


def peak_spectra(run, p: integ.Peak, y=None):
    """(apex, up-slope, down-slope) spectra of a peak, with the baseline spectrum (interpolated
    between the spectra at the peak's start and end) subtracted. Each is (index, spectrum)."""
    A = run.A.astype(float)
    i0, i1 = p.i0, p.i1
    y = run.chromatogram(run.default_wl, run.default_bw) if y is None else np.asarray(y, float)
    seg = y[i0:i1 + 1] - np.linspace(y[i0], y[i1], i1 - i0 + 1)
    k = i0 + int(np.argmax(seg))
    h = seg[k - i0]

    def base(i):
        f = 0.0 if i1 == i0 else (i - i0) / (i1 - i0)
        return (1 - f) * A[i0] + f * A[i1]
    # up / down slope: half height on each side of the apex
    up = k
    while up > i0 and seg[up - i0] > 0.5 * h:
        up -= 1
    dn = k
    while dn < i1 and seg[dn - i0] > 0.5 * h:
        dn += 1
    return [(i, A[i] - base(i)) for i in (k, up, dn)]


def purity(run, p: integ.Peak, trace_y=None):
    """Peak purity from the PDA spectra: similarity of the up- and down-slope spectra to the apex.
    Returns dict(index=min similarity, up=, down=, verdict=, apex_i=, lambda_max=[...])."""
    (k, s_apex), (u, s_up), (d, s_dn) = peak_spectra(run, p, trace_y)
    wl = run.wl
    su = similarity(wl, s_apex, wl, s_up)
    sd = similarity(wl, s_apex, wl, s_dn)
    idx = np.nanmin([su, sd]) if not (math.isnan(su) and math.isnan(sd)) else float("nan")
    hmax = float(np.max(s_apex[wl >= MIN_WL])) if np.any(wl >= MIN_WL) else 0.0
    if math.isnan(idx):
        verdict = "–"
    elif hmax < 2.0:
        verdict = "too small to judge"
    elif idx >= 0.995:
        verdict = "pure"
    elif idx >= 0.98:
        verdict = "probably pure"
    else:
        verdict = "possible co-elution"
    return {"index": idx, "up": su, "down": sd, "verdict": verdict, "apex_i": k, "up_i": u, "down_i": d,
            "apex_spec": s_apex, "up_spec": s_up, "down_spec": s_dn, "lambda_max": lambda_max(wl, s_apex)}


# =============================================================================
# standards library (UV spectra + retention times)
def library_path():
    from PySide6 import QtCore
    d = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.AppDataLocation) or \
        os.path.join(os.path.expanduser("~"), ".wombatgc")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, "uv_standards.json")


@dataclass
class Standard:
    name: str
    rt: float                       # min
    wl: list
    spectrum: list                  # absorbance (any scale - only the shape is used)
    source: str = ""
    method: str = ""
    added: str = ""
    note: str = ""


class StandardsLibrary:
    def __init__(self, path=None):
        self.path = path or library_path()
        self.items: list[Standard] = []
        self.load()

    def load(self):
        self.items = []
        try:
            with open(self.path, encoding="utf-8") as fh:
                data = json.load(fh)
            for d in data.get("standards", []):
                self.items.append(Standard(**{k: v for k, v in d.items() if k in Standard.__dataclass_fields__}))
        except (OSError, ValueError, TypeError):
            pass

    def save(self):
        tmp = self.path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump({"app": "WombatGC UV standards", "version": 1,
                       "standards": [asdict(s) for s in self.items]}, fh)
        os.replace(tmp, self.path)

    def add(self, name, rt, wl, spectrum, source="", method="", note=""):
        s = Standard(name=name, rt=float(rt), wl=[round(float(x), 3) for x in wl],
                     spectrum=[round(float(x), 5) for x in spectrum], source=source, method=method,
                     added=time.strftime("%Y-%m-%d"), note=note)
        self.items = [x for x in self.items if not (x.name == name and x.method == method)]
        self.items.append(s)
        self.save()
        return s

    def remove(self, k):
        del self.items[k]
        self.save()

    def import_file(self, fn):
        other = StandardsLibrary(fn)
        names = {(s.name, s.method) for s in self.items}
        n = 0
        for s in other.items:
            if (s.name, s.method) not in names:
                self.items.append(s)
                n += 1
        self.save()
        return n

    def export_file(self, fn, items=None):
        with open(fn, "w", encoding="utf-8") as fh:
            json.dump({"app": "WombatGC UV standards", "version": 1,
                       "standards": [asdict(s) for s in (items or self.items)]}, fh, indent=1)

    def search(self, wl, spectrum, rt=None, rt_tol=0.3, n=5):
        """Best matches: [(standard, similarity 0-1, rt difference or None)], spectrum first,
        then retention time as a tie-breaker; standards outside rt_tol are kept but flagged."""
        out = []
        for s in self.items:
            sim = similarity(wl, spectrum, s.wl, s.spectrum)
            if math.isnan(sim):
                continue
            drt = (rt - s.rt) if rt is not None else None
            out.append((s, sim, drt))
        out.sort(key=lambda x: (-(x[1] - (0.02 if (x[2] is not None and abs(x[2]) > rt_tol) else 0))))
        return out[:n]


# =============================================================================
# calibration
@dataclass
class CalPoint:
    sample: str
    conc: float
    response: float
    rt: float = 0.0
    use: bool = True


@dataclass
class Calibration:
    compound: str = "Compound"
    unit: str = "mg/L"
    response: str = "area"            # "area" or "height"
    through_origin: bool = False
    points: list = field(default_factory=list)
    results: list = field(default_factory=list)    # [dict(sample, rt, response, conc, flag)]

    def fit(self):
        """(slope, intercept, r2, n, s_yx) of response = slope*conc + intercept."""
        pts = [p for p in self.points if p.use]
        n = len(pts)
        if n < 2:
            return None
        x = np.array([p.conc for p in pts], float)
        y = np.array([p.response for p in pts], float)
        if self.through_origin:
            b = 0.0
            a = float(np.dot(x, y) / np.dot(x, x)) if np.dot(x, x) else 0.0
            dof = max(n - 1, 1)
        else:
            a, b = (float(v) for v in np.polyfit(x, y, 1))
            dof = max(n - 2, 1)
        yhat = a * x + b
        ss_res = float(np.sum((y - yhat) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
        syx = math.sqrt(ss_res / dof) if dof > 0 else float("nan")
        return a, b, r2, n, syx

    def lod_loq(self):
        f = self.fit()
        if f is None or not f[0]:
            return None, None
        a, b, r2, n, syx = f
        return 3.3 * syx / abs(a), 10 * syx / abs(a)

    def quantify(self, response, dilution=1.0):
        f = self.fit()
        if f is None or not f[0]:
            return None, "no calibration yet"
        a, b = f[0], f[1]
        conc = (response - b) / a * (dilution or 1.0)
        xs = [p.conc for p in self.points if p.use]
        raw = (response - b) / a
        flag = ""
        if raw > max(xs) * 1.0001:
            flag = "above the highest standard (extrapolated)"
        elif raw < min(xs) * 0.9999:
            flag = "below the lowest standard"
        lod, loq = self.lod_loq()
        if loq is not None and raw < loq:
            flag = "below LOQ" if raw >= (lod or 0) else "below LOD"
        return conc, flag

    def to_json(self):
        return asdict(self)

    @classmethod
    def from_json(cls, d):
        c = cls(**{k: v for k, v in d.items() if k in ("compound", "unit", "response", "through_origin")})
        c.points = [CalPoint(**p) for p in d.get("points", [])]
        c.results = list(d.get("results", []))
        return c


# =============================================================================
# system suitability
def suitability(times, y, peaks, t0=None, noise_window=None):
    """Rows of dict per peak (in retention order): tR, k, N, tailing, asymmetry, Rs (to previous),
    S/N, w½. t0 = column dead time (min); noise_window = (t_a, t_b) quiet baseline region."""
    t = np.asarray(times, float)
    y = np.asarray(y, float)
    if noise_window:
        a, b = sorted(noise_window)
        m = (t >= a) & (t <= b)
        seg = y[m]
    else:
        seg = None
    if seg is not None and seg.size >= 5:
        x = np.arange(seg.size)
        resid = seg - np.polyval(np.polyfit(x, seg, 1), x)
        noise_pp = float(resid.max() - resid.min())
    else:
        noise_pp = 6.0 * integ.estimate_noise(y)        # ~ peak-to-peak for Gaussian noise
    rows = []
    prev = None
    for p in sorted(peaks, key=lambda q: q.rt_apex):
        sh = integ.peak_shape(t, y, p)
        if not sh:
            continue
        r = {"peak": p, "tR": sh["tR"], "w_half": sh["w_half"], "N": sh["N"], "tailing": sh["tailing"],
             "asymmetry": sh["asymmetry"], "height": sh["height"],
             "k": (sh["tR"] - t0) / t0 if t0 else float("nan"),
             "SN": 2 * sh["height"] / noise_pp if noise_pp > 0 else float("nan"),
             "Rs": float("nan"), "alpha": float("nan")}
        if prev is not None:
            r["Rs"] = 1.18 * (sh["tR"] - prev["tR"]) / (sh["w_half"] + prev["w_half"]) \
                if (sh["w_half"] + prev["w_half"]) > 0 else float("nan")
            if t0 and prev["tR"] > t0:
                r["alpha"] = (sh["tR"] - t0) / (prev["tR"] - t0)
        rows.append(r)
        prev = r
    return rows, noise_pp
