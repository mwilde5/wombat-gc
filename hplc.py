"""
hplc.py - read HPLC data with UV / photodiode-array (PDA, DAD) and refractive-index detectors.

Supported:
  * Shimadzu LabSolutions data (.lcd): PDA 3D data (every wavelength at every time point),
    UV / VWD detector channels (single or dual wavelength), RID, plus the sample details and a
    summary of the method (flow, gradient time programme, oven, injection volume, wavelengths).
  * Shimadzu batch files (.lcb): the .lcd data files acquired with that batch, found in the same
    folder.
  * Agilent ChemStation / OpenLab .D folders and OpenLab .dx archives (via rainbow-api):
    multiple-wavelength (MWD) and diode-array (DAD) signals (.ch), DAD spectra (.uv),
    refractive-index (RID) and other detector channels.

The Shimadzu .lcd format is an OLE compound file. Chromatograms ("LSS Raw Data/Chromatogram ChN")
and PDA scans ("PDA 3D Raw Data/3D Raw Data") use the same record layout: a 24-byte "RC" header
(sampling period / points / record length), then blocks of [uint16 length][codes][uint16 length].
Each block starts with an absolute value followed by differences, stored as variable-length
signed integers whose first bits give their length (000: 5-bit, 001: 13-bit, 010: 21-bit, 011: 29-bit).
"""
from __future__ import annotations

import datetime as _dt
import os
import re
import struct
from dataclasses import dataclass, field

import numpy as np

import gcms_reader as gr

HPLC_EXTS = (".lcd", ".lcb", ".dx")


# =============================================================================
# data model
@dataclass
class Channel:
    key: str                    # unique within the file, e.g. "ch1", "MWD1A"
    label: str                  # shown to the user, e.g. "254 nm  (MWD1 A)"
    times: np.ndarray           # minutes
    y: np.ndarray               # signal in `unit`
    unit: str = "mAU"
    detector: str = "UV"        # UV, RI, FLD, ELSD …
    wavelength: float | None = None
    bandwidth: float | None = None


@dataclass
class PDA:
    times: np.ndarray           # minutes, one per spectrum
    wl: np.ndarray              # nm
    A: np.ndarray               # (n_times, n_wl) absorbance, mAU (float32)
    detector: str = "PDA"
    default_wl: float | None = None
    default_bw: float = 4.0


@dataclass
class HPLCData:
    path: str
    name: str
    source: str
    channels: list = field(default_factory=list)
    pda: PDA | None = None
    meta: dict = field(default_factory=dict)          # sample details
    method: list = field(default_factory=list)        # method summary lines
    gradient: list = field(default_factory=list)      # [(time min, %B)]

    def sources(self):
        """[(key, label)] - the data sets in this file, PDA first."""
        out = []
        if self.pda is not None:
            p = self.pda
            out.append(("pda", f"{p.detector} 3D  ({p.wl.min():.0f}–{p.wl.max():.0f} nm)"))
        out += [(c.key, c.label) for c in self.channels]
        return out


# =============================================================================
# UV / PDA run for the chromatography windows
class UVRun(gr.GCMSRun):
    """A PDA run in the chromatography window's terms: one UV spectrum per time point.
    'EIC' becomes the chromatogram at a wavelength (mean over a bandwidth)."""

    def __init__(self, data: HPLCData, pda: PDA):
        n, nw = pda.A.shape
        self.A = pda.A
        self.wl = pda.wl.astype(float)
        self.pda = pda
        self.data = data
        wl0 = pda.default_wl if pda.default_wl is not None else default_wavelength(self.wl)
        self.default_wl, self.default_bw = float(wl0), float(pda.default_bw or 4.0)
        meta = dict(data.meta)
        meta.update({"spectrum_kind": "uv", "detector": pda.detector, "signal_unit": "mAU",
                     "mz_grid": 0.001, "mz_decimals": 2, "mz_label_decimals": 0})
        super().__init__(path=data.path, name=data.name, source=data.source + f" · {pda.detector}",
                         times=pda.times.astype(float), mz=np.tile(self.wl, n),
                         intensity=self.A.astype(float).ravel(),
                         offsets=np.arange(n + 1, dtype=np.int64) * nw, metadata=meta,
                         stored_tic=self.chromatogram(self.default_wl, self.default_bw))

    @property
    def signal_label(self):
        return "Absorbance (mAU)"

    @property
    def trace_name(self):
        return f"{self.default_wl:g} nm"

    def columns(self, target, bw):
        half = max(float(bw), 0.0) / 2
        m = np.nonzero(np.abs(self.wl - target) <= half + 1e-9)[0]
        if m.size == 0:
            m = np.array([int(np.argmin(np.abs(self.wl - target)))])
        return m

    def chromatogram(self, target, bw=4.0):
        """Mean absorbance over target ± bw/2 nm at every time point."""
        return self.A[:, self.columns(target, bw)].astype(float).mean(axis=1)

    def eic(self, target_mz, tol=4.0):            # tol is the bandwidth (nm) here
        return self.chromatogram(target_mz, tol)

    def max_plot(self, lo=None, hi=None):
        lo = 210.0 if lo is None else lo
        hi = self.wl.max() if hi is None else hi
        m = (self.wl >= lo) & (self.wl <= hi)
        if not m.any():
            m[:] = True
        return self.A[:, m].astype(float).max(axis=1)

    def spectrum(self, i):
        return self.wl.copy(), self.A[int(i)].astype(float)

    def spectrum_range(self, i0, i1, bin_width=None):
        i0, i1 = sorted((int(i0), int(i1)))
        return self.wl.copy(), self.A[i0:i1 + 1].astype(float).mean(axis=0)

    def spectrum_scans(self, idx, bin_width=None):
        idx = np.unique(np.asarray(idx, dtype=np.int64))
        if idx.size == 0:
            return np.zeros(0), np.zeros(0)
        return self.wl.copy(), self.A[idx].astype(float).mean(axis=0)

    def subtract(self, spec, bkg):
        smz, si = spec
        bmz, bi = bkg
        if smz.size == bmz.size:
            return smz, si - bi
        return smz, si - np.interp(smz, bmz, bi)


def default_wavelength(wl):
    for w in (254.0, 250.0, 280.0, 220.0):
        if wl.min() <= w <= wl.max():
            return w
    return float(wl[len(wl) // 2])


def make_run(data: HPLCData, key=None):
    """GCMSRun for one data set of the file (key from data.sources(); default the first)."""
    srcs = data.sources()
    if not srcs:
        raise ValueError(f"No chromatographic data in {data.path}")
    key = key if key in [k for k, _ in srcs] else srcs[0][0]
    if key == "pda":
        return UVRun(data, data.pda)
    c = next(c for c in data.channels if c.key == key)
    meta = dict(data.meta)
    meta.update({"detector": c.label, "signal_unit": c.unit, "signal": c.key,
                 "mz_grid": 1.0, "mz_decimals": 2, "mz_label_decimals": 0, "hplc_detector": c.detector})
    if c.wavelength:
        meta["wavelength_nm"] = c.wavelength
    z = np.zeros(0)
    return gr.GCMSRun(path=data.path, name=data.name, source=f"{data.source} · {c.label}", times=c.times,
                      mz=z, intensity=z.copy(), offsets=np.zeros(len(c.times) + 1, dtype=np.int64),
                      metadata=meta, stored_tic=c.y)


# =============================================================================
# Shimadzu LabSolutions .lcd
def _decode_block(d: bytes, p: int, stop: int):
    """Variable-length signed integers (absolute first value, then differences) -> cumulative."""
    out = []
    ap = out.append
    while p < stop:
        b = d[p]
        if b < 0x20:
            v = b - 0x20 if b & 0x10 else b
            p += 1
        elif b < 0x40:
            v = ((b & 0x1F) << 8) | d[p + 1]
            if v & 0x1000:
                v -= 0x2000
            p += 2
        elif b < 0x60:
            v = ((b & 0x1F) << 16) | (d[p + 1] << 8) | d[p + 2]
            if v & 0x100000:
                v -= 0x200000
            p += 3
        elif b < 0x80:
            v = ((b & 0x1F) << 24) | (d[p + 1] << 16) | (d[p + 2] << 8) | d[p + 3]
            if v & 0x10000000:
                v -= 0x20000000
            p += 4
        else:
            raise ValueError(f"unexpected code 0x{b:02x} at byte {p}")
        ap(v)
    return np.cumsum(np.asarray(out, dtype=np.int64))


def _read_records(d: bytes):
    """All 'RC' records of a stream -> list of (header ints, values)."""
    out = []
    p = 0
    while p + 24 <= len(d):
        sig, a, b, nbytes = struct.unpack_from("<2s2xiii", d, p)
        if sig != b"RC" or nbytes <= 0:
            break
        q = p + 24
        end = min(p + nbytes, len(d))
        parts = []
        while q + 2 <= end:
            n = struct.unpack_from("<H", d, q)[0]
            if n == 0:
                break
            parts.append(_decode_block(d, q + 2, q + 2 + n))
            q += n + 4
        out.append(((a, b, nbytes), np.concatenate(parts) if parts else np.zeros(0, np.int64)))
        p += nbytes
    return out


def _hexd(h):
    try:
        return struct.unpack("<d", bytes.fromhex(h))[0]
    except Exception:
        return None


def _f32(h):
    try:
        return struct.unpack("<f", bytes.fromhex(h))[0]
    except Exception:
        return None


def _xml_text(o, name):
    try:
        raw = o.openstream(name).read()
    except Exception:
        return ""
    if len(raw) > 1 and raw[1:2] == b"\x00" and raw[0:1] != b"\x00":
        return raw.decode("utf-16-le", "ignore")
    i = raw.find(b"<")
    if i > 0 and raw[i + 1:i + 2] == b"\x00":
        return raw[i:].decode("utf-16-le", "ignore")
    return raw.decode("latin-1", "ignore")


def _sto(v):
    """LabSolutions property values: '@StoX@<hex utf-8>' strings, '@FtoX@<hex float>' numbers."""
    m = re.match(r"@StoX@([0-9A-Fa-f]*)", v or "")
    if m:
        try:
            return bytes.fromhex(m.group(1)).decode("utf-8", "replace")
        except ValueError:
            return v
    m = re.match(r"@FtoX@([0-9A-Fa-f]*)", v or "")
    if m:
        h = m.group(1)
        try:
            if len(h) == 8:
                return struct.unpack(">f", bytes.fromhex(h))[0]
            if len(h) == 16:
                return struct.unpack(">d", bytes.fromhex(h))[0]
            return float(int(h, 16))
        except ValueError:
            return v
    return v


def _file_properties(o):
    try:
        raw = o.openstream("File Property").read()
    except Exception:
        return {}
    i = raw.find(b"<?xml")
    s = raw[i:].decode("latin-1", "ignore") if i >= 0 else ""
    out = {}
    for tag in ("smpl_name", "smpl_id", "smpl_type", "vial_num", "inj_vol", "operator_name", "datafile",
                "methodfile", "batchfile", "dwLowDateTime", "dwHighDateTime", "tray_name", "dil_factor",
                "smpl_amount", "is_amount1"):
        m = re.search(rf"<{tag}>(.*?)</{tag}>", s)
        if m and tag not in out:
            out[tag] = _sto(m.group(1))
    try:
        lo = int(out.get("dwLowDateTime")) & 0xFFFFFFFF
        hi = int(out.get("dwHighDateTime")) & 0xFFFFFFFF
        ft = (hi << 32) | lo
        if ft:
            out["acquired"] = (_dt.datetime(1601, 1, 1) + _dt.timedelta(microseconds=ft / 10)) \
                .strftime("%d %b %Y %H:%M")
    except (TypeError, ValueError, OverflowError):
        pass
    return out


def _params(xml):
    """{ID: value} for <UPD ID=..><Val>..</Val><Type>..</Type> entries (floats decoded)."""
    out = {}
    for k, v, ty in re.findall(r'<UPD ID="([^"]+)"><Val>([^<]*)</Val><Type>(\d+)</Type>', xml):
        if ty == "4" and len(v) == 8:
            out[k] = _f32(v)
        else:
            out[k] = v
    return out


TP_CODES = {5: "B conc. (%)", 6: "C conc. (%)", 7: "D conc. (%)", 97: "Stop"}


def _method_summary(o):
    lines, gradient = [], []
    lc = _xml_text(o, "GUMM_Information/ShimadzuLC.1/GUC.1.METHOD")
    P = _params(lc)
    flow = next((P[k] for k in P if k.endswith("$tflow") and isinstance(P[k], float) and P[k] > 0), None)
    b0 = next((P[k] for k in ("LPGE$bconc", "HPGE$bconc", "BG$bconc", "ISO$bconc")
               if isinstance(P.get(k), float)), None)
    if flow:
        lines.append(f"Flow rate: {flow:g} mL/min")
    if isinstance(P.get("OVEN$ovent"), float) and P.get("OVEN$use", 1):
        lines.append(f"Column oven: {P['OVEN$ovent']:g} °C")
    if isinstance(P.get("SIL_InjectionVolume"), float):
        lines.append(f"Injection volume: {P['SIL_InjectionVolume']:g} µL")
    for k in ("wave", "wave2"):
        if isinstance(P.get(k), float) and P[k] > 0:
            lines.append(f"UV detector wavelength {'1' if k == 'wave' else '2'}: {P[k]:g} nm")
    # time programme
    tp = re.search(r'<TP Name="LC".*?</TP>', lc, re.S)
    steps = []
    if tp:
        for tm, code, val in re.findall(
                r'<TPD ID="TMPGtime"><Val>(\w+)</Val>.*?<TPD ID="TMPGcode"><Val>(\d+)</Val>.*?'
                r'<TPD ID="TMPGdata"><Val>(\w*)</Val>', tp.group(0), re.S):
            t = _f32(tm)
            c = int(code)
            v = _f32(val) if len(val) == 8 else None
            steps.append((t, c, v))
    if steps:
        prog = []
        for t, c, v in steps:
            name = TP_CODES.get(c, f"event {c}")
            prog.append(f"{t:.2f} min  {name}" + (f" {v:g}" if v is not None and c != 97 else ""))
            if c == 5 and v is not None:
                gradient.append((float(t), float(v)))
        lines.append("Time programme: " + "; ".join(prog))
        if gradient:
            if b0 is not None and gradient[0][0] > 0.02:
                gradient.insert(0, (0.0, float(b0)))
            elif b0 is not None and gradient[0][0] <= 0.02:
                gradient[0] = (0.0, gradient[0][1])
            stop = next((t for t, c, _ in steps if c == 97), None)
            if stop:
                gradient.append((float(stop), gradient[-1][1]))
    elif b0 is not None:
        lines.append(f"Mobile phase B: {b0:g} % (isocratic)")
    pda = _params(_xml_text(o, "GUMM_Information/ShimadzuPDA.1/PDA.1.METHOD"))
    if pda:
        st, ed = pda.get("StWav"), pda.get("EdWav")
        try:
            lines.append(f"PDA range: {float(st) / 100:g}–{float(ed) / 100:g} nm, "
                         f"sampling {float(pda.get('SmplRt', 0)) / 1000:g} s")
        except (TypeError, ValueError):
            pass
        chans = []
        for k in range(1, 9):
            w = pda.get(f"AN$Wave#{k}")
            if w is None:
                break
            try:
                chans.append((float(w) / 100, float(pda.get(f"AN$BndWid#{k}", 4))))
            except ValueError:
                pass
        uniq = sorted(set(chans))
        if uniq:
            lines.append("PDA chromatogram channels: " + ", ".join(f"{w:g} nm (bandwidth {b:g} nm)" for w, b in uniq))
    return lines, gradient, pda, P


def _detectors(o):
    """{DSID: (name, model, CF, rate ms)} from the raw-data item table."""
    x = _xml_text(o, "LSS Raw Data/2D Data Item")
    out = {}
    for dii in re.findall(r"<DII .*?</DII>", x, re.S):
        g = lambda t: (re.search(f"<{t}>(.*?)</{t}>", dii) or [None, ""])[1]
        out[g("DSID")] = (g("DN"), g("DSN"), _hexd(g("CF")) or 1.0, int(g("Rate") or 0), g("CHN"))
    return out


def read_lcd(path: str) -> HPLCData:
    try:
        import olefile
    except ImportError as e:  # pragma: no cover
        raise ImportError("Reading Shimadzu .lcd files needs:  pip install olefile") from e
    o = olefile.OleFileIO(path)
    try:
        props = _file_properties(o)
        lines, gradient, pda_par, lc_par = _method_summary(o)
        name = props.get("smpl_name") or os.path.splitext(os.path.basename(path))[0]
        meta = {"sample": props.get("smpl_name", ""), "sample_id": props.get("smpl_id", ""),
                "sample_type": props.get("smpl_type", ""), "vial": props.get("vial_num", ""),
                "injection_volume_uL": props.get("inj_vol", ""), "dilution_factor": props.get("dil_factor", ""),
                "acquired": props.get("acquired", ""), "operator": props.get("operator_name", ""),
                "method": os.path.basename(str(props.get("methodfile", "")).replace("\\", "/")),
                "batch": os.path.basename(str(props.get("batchfile", "")).replace("\\", "/"))}
        dets = _detectors(o)
        channels = []
        # detector channels (UV/VWD, RID, …)
        for k in range(1, 17):
            sname = f"LSS Raw Data/Chromatogram Ch{k}"
            if not o.exists(sname) or o.get_size(sname) < 32:
                continue
            recs = _read_records(o.openstream(sname).read())
            if not recs:
                continue
            (period, npts, _), vals = recs[0]
            info = next((v for kk, v in dets.items() if re.search(rf"CH#{k}$", kk)), None) or \
                next((v for kk, v in dets.items() if v[4] == f"Ch{k}"), None)
            dn, model, cf, rate, _ = info or (f"Channel {k}", "", 1.0, period, "")
            period = period or rate or 1000
            n = min(npts or vals.size, vals.size)
            y = vals[:n].astype(float) * cf          # µV  (1 µV = 1 µAU on Shimadzu UV detectors)
            times = np.arange(n) * period / 60000.0
            det, unit, wl = "UV", "mAU", None
            if re.search(r"RID|refract", f"{dn} {model}", re.I):
                det, unit = "RI", "µRIU"
            elif re.search(r"RF-|fluor", f"{dn} {model}", re.I):
                det, unit = "FLD", "mV"
            if det == "UV":
                y = y / 1000.0
                w = lc_par.get("wave" if k == 1 else "wave2")
                wl = float(w) if isinstance(w, float) and w > 0 else None
            elif det == "FLD":
                y = y / 1000.0
            label = (f"{wl:g} nm  ({dn}{', ' + model if model else ''})" if wl else
                     f"{dn}{' (' + model + ')' if model else ''}")
            channels.append(Channel(key=f"ch{k}", label=label, times=times, y=y, unit=unit, detector=det,
                                    wavelength=wl))
        # PDA 3D data
        pda = None
        sname = "PDA 3D Raw Data/3D Raw Data"
        if o.exists(sname) and o.get_size(sname) > 24:
            recs = _read_records(o.openstream(sname).read())
            wt = o.openstream("PDA 3D Raw Data/Wavelength Table").read()
            nw = struct.unpack_from("<i", wt, 0)[0]
            wl = np.array(struct.unpack_from(f"<{nw}i", wt, 4), float) / 100.0
            rows = [v[:nw] for _, v in recs if v.size >= nw]
            A = np.vstack(rows).astype(np.float32) / 1000.0 if rows else np.zeros((0, nw), np.float32)  # µAU -> mAU
            try:
                rate = float(pda_par.get("SmplRt") or 0)
            except (TypeError, ValueError):
                rate = 0
            if not rate:
                st = o.openstream("PDA 3D Raw Data/Status").read()
                rate = struct.unpack_from("<i", st, 24)[0] if len(st) >= 28 else 640
            times = np.arange(A.shape[0]) * rate / 60000.0
            dwl, dbw = None, 4.0
            try:
                dwl = float(pda_par.get("AN$Wave#1")) / 100
                dbw = float(pda_par.get("AN$BndWid#1", 4))
            except (TypeError, ValueError):
                pass
            model = next((v[1] for v in dets.values() if "PDA" in v[0]), "") or "SPD-M"
            if A.size:
                pda = PDA(times=times, wl=wl, A=A, detector="PDA", default_wl=dwl, default_bw=dbw)
                meta["pda_model"] = model
        model = ", ".join(sorted({v[1] for v in dets.values() if v[1]}))
        return HPLCData(path=path, name=name, source=f"Shimadzu LabSolutions {os.path.basename(path)}",
                        channels=channels, pda=pda, meta={k: v for k, v in meta.items() if v not in ("", None)},
                        method=lines + ([f"Modules: {model}"] if model else []), gradient=gradient)
    finally:
        o.close()


def lcd_batch_name(path):
    """The batch file a .lcd was acquired with (basename), or ''."""
    try:
        import olefile
        o = olefile.OleFileIO(path)
        try:
            b = _file_properties(o).get("batchfile", "")
        finally:
            o.close()
        return os.path.basename(str(b).replace("\\", "/"))
    except Exception:
        return ""


def batch_files(lcb_path):
    """Data files (.lcd) in the batch file's folder that were acquired with this batch, in run order.
    Falls back to every .lcd in the folder."""
    folder = os.path.dirname(os.path.abspath(lcb_path))
    want = os.path.basename(lcb_path).lower()
    want_core = re.sub(r"^[0-9a-f]{8}-", "", want)          # tolerate a prefix added when files are copied
    lcds = sorted(os.path.join(folder, f) for f in os.listdir(folder) if f.lower().endswith(".lcd"))
    mine = [p for p in lcds if lcd_batch_name(p).lower() in (want, want_core)]
    return mine or lcds


# =============================================================================
# Agilent .D / .dx (rainbow-api)
def _agilent_wavelength(sig):
    m = re.search(r"Sig\s*=\s*([\d.]+)\s*,\s*([\d.]+)", sig or "")
    if m:
        return float(m.group(1)), float(m.group(2))
    return None, None


def has_agilent_lc(path):
    """True for an Agilent .D folder holding LC detector data (DAD/MWD/VWD/RID … .ch or .uv)."""
    try:
        names = [n.lower() for n in os.listdir(path)]
    except OSError:
        return False
    if any(n.endswith(".uv") for n in names):
        return True
    return any(re.match(r"(dad|mwd|vwd|rid|fld|adc|elsd|cad)\d", n) and n.endswith(".ch") for n in names)


def read_agilent(path: str) -> HPLCData:
    try:
        import rainbow as rb
    except ImportError as e:  # pragma: no cover
        raise ImportError("Reading Agilent data needs:  pip install rainbow-api") from e
    d = rb.read(path)
    name = os.path.splitext(os.path.basename(path.rstrip("/\\")))[0]
    channels, pda, meta = [], None, {}
    for f in d.datafiles:
        fn = getattr(f, "name", "") or ""
        md = dict(getattr(f, "metadata", {}) or {})
        for k in ("notebook", "date", "method", "vialpos", "operator"):
            if md.get(k) and k not in meta:
                meta[{"notebook": "sample", "date": "acquired", "vialpos": "vial"}.get(k, k)] = str(md[k])
        x = np.asarray(f.xlabels, float)
        y = np.asarray(f.ylabels)
        data = np.asarray(f.data, float)
        det = (getattr(f, "detector", "") or "").upper()
        if fn.lower().endswith(".uv") and data.ndim == 2 and data.shape[1] > 1:
            wl = y.astype(float)
            pda = PDA(times=x, wl=wl, A=data.astype(np.float32), detector="DAD")
            continue
        if data.ndim == 2:
            data = data[:, 0]
        sig = str(md.get("signal", "")) or os.path.splitext(fn)[0]
        stem = os.path.splitext(fn)[0].upper()
        wl, bw = _agilent_wavelength(sig)
        unit = str(md.get("unit", "")) or ("mAU" if wl else "")
        if stem.startswith("RID") or det == "RI" or "refract" in sig.lower():
            kind, unit = "RI", unit or "nRIU"
            label = f"Refractive index  ({stem})"
        elif wl:
            kind = "UV"
            label = f"{wl:g} nm  ({stem}{', bw ' + format(bw, 'g') + ' nm' if bw else ''})"
        else:
            kind = det or re.sub(r"\d.*$", "", stem) or "Signal"
            label = f"{stem}  ({sig})" if sig and sig != stem else stem
        channels.append(Channel(key=stem or fn, label=label, times=x, y=data, unit=unit or "", detector=kind,
                                wavelength=wl, bandwidth=bw))
    if not channels and pda is None:
        raise ValueError(f"No LC detector data found in {path}")
    channels.sort(key=lambda c: (c.detector != "UV", c.wavelength or 0, c.key))
    base = os.path.basename(path.rstrip("/\\"))
    return HPLCData(path=path, name=name, source=f"Agilent {base}",
                    channels=channels, pda=pda, meta=meta)


def read_any(path: str) -> HPLCData:
    low = path.lower().rstrip("/\\")
    if low.endswith(".lcd"):
        return read_lcd(path)
    if low.endswith(".lcb"):
        files = batch_files(path)
        if not files:
            raise FileNotFoundError("No .lcd data files for this batch were found in its folder.")
        return read_lcd(files[0])
    return read_agilent(path)
