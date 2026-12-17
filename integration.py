"""
integration.py - manual peak integration on a chromatogram trace.

Area is the trapezoidal integral of (signal - baseline) between the chosen start and
end scans, with time in SECONDS, so units are counts·s.  Agilent software uses its own
scaling, so absolute numbers will differ from ChemStation/MassHunter reports, but
ratios between peaks (and calibration curves built from these areas) are unaffected.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz   # numpy 1.x / 2.x

BASELINES = {
    "line": "Straight line between start and end",
    "horizontal": "Horizontal at lower end point",
    "zero": "Zero (drop to x-axis)",
}


@dataclass
class Peak:
    trace_key: str       # e.g. "TIC" or "EIC 176±0.5"
    i0: int              # first scan index
    i1: int              # last scan index
    baseline: str        # key of BASELINES
    t_start: float
    t_end: float
    rt_apex: float
    height: float
    area: float
    b0: float            # baseline value at start
    b1: float            # baseline value at end
    note: str = ""
    label_pos: tuple | None = None   # label position (data coords), None = just above the apex
    label_manual: bool = False       # True when the user dragged it there (kept as-is in exports)

    def baseline_at(self, t):
        if self.t_end == self.t_start:
            return np.full_like(np.asarray(t, float), self.b0)
        return self.b0 + (self.b1 - self.b0) * (np.asarray(t, float) - self.t_start) / (self.t_end - self.t_start)


def snap_to_valley(y: np.ndarray, i: int, window: int) -> int:
    """Move index i to the lowest point within ±window scans."""
    if window <= 0:
        return i
    a, b = max(0, i - window), min(len(y), i + window + 1)
    return a + int(np.argmin(y[a:b]))


def integrate(times: np.ndarray, y: np.ndarray, t0: float, t1: float, trace_key: str,
              baseline: str = "line", snap_window: int = 0) -> Peak | None:
    """Integrate trace y between retention times t0 and t1 (minutes)."""
    t0, t1 = sorted((t0, t1))
    i0 = int(np.argmin(np.abs(times - t0)))
    i1 = int(np.argmin(np.abs(times - t1)))
    if snap_window:
        # keep the two ends from snapping past each other
        w = min(snap_window, max(0, (i1 - i0) // 3))
        i0, i1 = snap_to_valley(y, i0, w), snap_to_valley(y, i1, w)
        i0, i1 = sorted((i0, i1))
    if i1 - i0 < 2:
        return None
    t = times[i0:i1 + 1]
    seg = y[i0:i1 + 1].astype(float)
    if baseline == "zero":
        b0 = b1 = 0.0
    elif baseline == "horizontal":
        b0 = b1 = float(min(seg[0], seg[-1]))
    else:
        b0, b1 = float(seg[0]), float(seg[-1])
    base = b0 + (b1 - b0) * (t - t[0]) / (t[-1] - t[0])
    above = seg - base
    area = float(_trapz(above, t * 60.0))
    k = int(np.argmax(above))
    return Peak(trace_key=trace_key, i0=i0, i1=i1, baseline=baseline,
                t_start=float(t[0]), t_end=float(t[-1]), rt_apex=float(t[k]),
                height=float(above[k]), area=area, b0=b0, b1=b1)


def recompute(peak: Peak, times: np.ndarray, y: np.ndarray) -> Peak:
    """Re-integrate an existing peak on (possibly changed) data, keeping its bounds."""
    p = integrate(times, y, times[peak.i0], times[peak.i1], peak.trace_key, peak.baseline, 0)
    if p is not None:
        p.note = peak.note
    return p or peak


# ---------------------------------------------------------------------------
# automatic peak finding (shared by the chromatography and comparison windows)
def estimate_noise(y, seg=60):
    """Baseline noise: standard deviation about a straight line in short stretches of the trace,
    taking the quiet ones (20th percentile). Robust to drift, solvent peaks and smooth,
    oversampled detector signals."""
    y = np.asarray(y, float)
    n = y.size // seg
    if n < 5:
        return float(np.std(y)) or 1.0
    Y = y[:n * seg].reshape(n, seg)
    x = np.arange(seg) - (seg - 1) / 2
    slope = (Y * x).sum(axis=1) / (x * x).sum()
    resid = Y - Y.mean(axis=1, keepdims=True) - slope[:, None] * x
    sd = np.sort(resid.std(axis=1))
    sd = sd[sd > 0]
    return float(sd[int(0.2 * sd.size)]) if sd.size else 1.0


def find_peaks_auto(t, y, noise, min_snr=20.0, min_rel=0.005, max_peaks=80):
    """Simple chromatographic peak finder -> list of (t_start, t_end) windows."""
    from scipy.signal import find_peaks, savgol_filter
    y = np.asarray(y, float)
    ys = savgol_filter(y, 7, 2) if y.size > 15 else y
    base = float(np.median(ys))
    # reference height for "% of largest": ignore a big early solvent peak
    i_max = int(np.argmax(ys))
    top = float(ys[i_max] - base) or 1.0
    if i_max < 0.3 * ys.size:
        j0, j1 = i_max, i_max
        while j0 > 0 and ys[j0 - 1] > base + 0.01 * top:
            j0 -= 1
        while j1 < ys.size - 1 and ys[j1 + 1] > base + 0.01 * top:
            j1 += 1
        rest = np.concatenate([ys[:j0], ys[j1 + 1:]])
        if rest.size:
            top = float(rest.max() - base) or top
    idx, props = find_peaks(ys, prominence=max(min_snr * noise, min_rel * top), width=2)
    if idx.size == 0:
        return []
    order = np.argsort(props["prominences"])[::-1][:max_peaks]
    out = []
    n = y.size
    for k in sorted(idx[order]):
        apex = ys[k]
        lo = k
        floor = np.median(ys) + 3 * noise
        while lo > 0 and ys[lo - 1] <= ys[lo] and ys[lo] > floor + 0.002 * apex:
            lo -= 1
        hi = k
        while hi < n - 1 and ys[hi + 1] <= ys[hi] and ys[hi] > floor + 0.002 * apex:
            hi += 1
        if hi - lo >= 3:
            out.append((float(t[lo]), float(t[hi])))
    return out


# ---------------------------------------------------------------------------
# peak shape and system-suitability figures
def _cross(t, y, k, level, step):
    """Time where y (baseline-corrected) crosses `level` walking from apex k in direction step."""
    i = k
    n = y.size
    while 0 <= i + step < n and y[i + step] > level:
        i += step
    j = i + step
    if not (0 <= j < n):
        return float(t[i])
    y1, y2 = y[i], y[j]
    f = 0.0 if y1 == y2 else (y1 - level) / (y1 - y2)
    return float(t[i] + f * (t[j] - t[i]))


def peak_shape(times, y, p: Peak):
    """Width at half height, plate number, USP tailing (5 %) and asymmetry (10 %) of a peak.
    Times in minutes; widths returned in minutes."""
    t = np.asarray(times, float)[p.i0:p.i1 + 1]
    yy = np.asarray(y, float)[p.i0:p.i1 + 1] - p.baseline_at(t)
    if yy.size < 3:
        return {}
    k = int(np.argmax(yy))
    h = float(yy[k])
    if h <= 0:
        return {}
    tr = float(t[k])
    out = {"tR": tr, "height": h}
    for frac, name in ((0.5, "half"), (0.1, "ten"), (0.05, "five")):
        a = _cross(t, yy, k, frac * h, -1)
        b = _cross(t, yy, k, frac * h, +1)
        out[f"w_{name}"] = b - a
        out[f"front_{name}"] = tr - a
        out[f"back_{name}"] = b - tr
    wh = out["w_half"]
    out["N"] = 5.54 * (tr / wh) ** 2 if wh > 0 else float("nan")
    out["tailing"] = out["w_five"] / (2 * out["front_five"]) if out["front_five"] > 0 else float("nan")
    out["asymmetry"] = out["back_ten"] / out["front_ten"] if out["front_ten"] > 0 else float("nan")
    return out
