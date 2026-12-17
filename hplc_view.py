"""
HPLC window: the chromatography window adapted for HPLC with UV / photodiode-array (PDA, DAD),
multiple-wavelength (MWD), variable-wavelength (VWD) and refractive-index (RID) detectors.

* chromatograms at any wavelength and bandwidth (several overlaid), max plot, detector channels
* a 2D time × wavelength map and a 3D view of the PDA data
* UV spectra with λmax, peak purity, a library of standard spectra, wavelength ratios
* calibration / quantitation and system suitability
"""
from __future__ import annotations

import json
import math
import os
import re
import traceback

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

import gcms_viewer as gv
import gcxgc_view as gxv
import hplc
import hplc_tools as ht
import integration as integ
import mesh_export as me
import plots_export as px
import tables
import view3d
from common import APP_NAME

OVERLAY_COLOURS = ["#C0392B", "#2E86C1", "#27AE60", "#8E44AD", "#D68910", "#17A589", "#7F8C8D"]
GRADIENT_COLOUR = "#7F8C8D"


# =============================================================================
# PDA map: a time × wavelength grid that the GCxGC 2D / 3D panels can show
class PDAGrid:
    """Looks like a GCxGC Fold to GCxGCPanel / View3DPanel: x = retention time (min),
    y = wavelength (nm) on a uniform grid."""

    def __init__(self, times, wl, A):
        times = np.asarray(times, float)
        wl = np.asarray(wl, float)
        self.t0 = float(times[0])
        self.tstep = float(np.median(np.diff(times))) if times.size > 1 else 0.01
        self.n1 = int(times.size)
        step = float(np.median(np.diff(wl))) if wl.size > 1 else 1.0
        self.wl0 = float(wl[0])
        self.dt = step                       # "row" size, in nm
        self.n2 = int(round((wl[-1] - wl[0]) / step)) + 1
        self.wlu = self.wl0 + np.arange(self.n2) * step
        A = np.asarray(A, float)
        if wl.size == self.n2 and np.allclose(wl, self.wlu, atol=step * 0.05):
            self.M = A
        else:                                # resample each spectrum onto the uniform grid
            self.M = np.vstack([np.interp(self.wlu, wl, row) for row in A])
        self.P = self.tstep * 60.0
        self.phase = 0.0

    def col_start_min(self, j):
        return self.t0 + np.asarray(j) * self.tstep

    @property
    def extent(self):
        return self.t0, self.t0 + self.n1 * self.tstep, self.wl0, self.wl0 + self.n2 * self.dt

    def pixel(self, x_min, y_nm):
        j = int(np.floor((x_min - self.t0) / self.tstep))
        r = int(np.floor((y_nm - self.wl0) / self.dt))
        return int(np.clip(j, 0, self.n1 - 1)), int(np.clip(r, 0, self.n2 - 1))

    def box_pixels(self, x0, x1, y0, y1):
        (ja, ra), (jb, rb) = self.pixel(min(x0, x1), min(y0, y1)), self.pixel(max(x0, x1), max(y0, y1))
        return ja, jb, ra, rb

    def matrix(self, _y=None):
        return self.M

    def scan_at(self, x_min, _y=None):
        return self.pixel(x_min, self.wl0)[0]


class PDAView3D(view3d.View3DPanel):
    """The GCxGC 3D panel, labelled for time × wavelength."""

    def set_marker(self, x_min, y_nm):
        g = self.gxp.fold
        super().set_marker(x_min, (y_nm - g.wl0) if g is not None else y_nm)

    def rebuild(self):
        super().rebuild()
        i, g = self.info, self.gxp.fold
        if i and g is not None and self.view is not None:
            self.lbl.setText(f"{i['x0']:.2f}–{i['x1']:.2f} min · {g.wl0 + i['y0']:.0f}–{g.wl0 + i['y1']:.0f} nm"
                             f"   |   {self.lbl_hint}")


# =============================================================================
class HPLCWindow(gv.MainWindow):
    TECHNIQUE = "HPLC (UV / PDA / RI)"

    def __init__(self):
        self.hd: hplc.HPLCData | None = None
        self._hd_path = None
        self.overlay_items = []
        self.grid = None
        self.std_lib = None
        super().__init__()
        self.setWindowTitle(f"{APP_NAME} – HPLC")
        self.chrom_title.setText("Open Shimadzu LabSolutions (.lcd, .lcb) or Agilent (.D, .dx) HPLC data "
                                 "(File ▸ Open, or drag it onto this window)")
        self.spec_title.setText("UV spectrum")
        self.act_open.setText("Open file…")
        self.act_open.setToolTip("Open Shimadzu .lcd / .lcb or Agilent OpenLab .dx (Ctrl+O)")
        self.act_open_cdf.setText("Open .D folder…")
        self.act_open_cdf.setToolTip("Open an Agilent ChemStation / OpenLab .D folder (Ctrl+Shift+O)")
        self.tb2.setVisible(False)
        self.src_combo.setToolTip("Which detector data to show: PDA / DAD (all wavelengths) or a single channel "
                                  "(UV wavelength, refractive index …)")
        # wavelength box instead of m/z
        self.trace_combo.blockSignals(True)
        self.trace_combo.clear()
        self.trace_combo.addItems(["Wavelength", "Max plot"])
        self.trace_combo.blockSignals(False)
        self.trace_combo.setToolTip("Chromatogram at the wavelength(s) typed beside it, or the max plot "
                                    "(highest absorbance at each time, 210 nm and above)")
        self.eic_edit.setPlaceholderText("nm, e.g. 254  or  220, 254, 280")
        self.eic_edit.setToolTip("Wavelength(s) in nm. Several, separated by commas, are overlaid; the first is the "
                                 "one integrated. Tip: double-click the spectrum or click the 2D map.")
        for lab in self.findChildren(QtWidgets.QLabel):
            if lab.text() == " ±":
                lab.setText("  bandwidth")
        self.eic_tol.blockSignals(True)
        self.eic_tol.setRange(1, 100)
        self.eic_tol.setDecimals(0)
        self.eic_tol.setSingleStep(1)
        self.eic_tol.setSuffix(" nm")
        self.eic_tol.setValue(float(self.settings.value("hplc/bw", 4)))
        self.eic_tol.setToolTip("Bandwidth: the chromatogram is the mean absorbance over this range "
                                "centred on the wavelength (4 nm is typical)")
        self.eic_tol.valueChanged.connect(lambda v: self.settings.setValue("hplc/bw", v))
        self.eic_tol.blockSignals(False)
        self.chk_rel.setChecked(False)
        # EI libraries don't apply; UV standards have their own tab
        k = self.tabs.indexOf(self.lib_panel)
        if k >= 0:
            self.tabs.removeTab(k)
        self.lib_panel.on_spectrum_changed = lambda: None
        for a in self.menuBar().actions():
            if a.text().replace("&", "") == "Library":
                a.setVisible(False)
        self._build_hplc_ui()
        if hasattr(self, "act_3d"):
            self.act_3d.setVisible(False)        # the GCxGC 3D view; the PDA one is under the map

    # ------------------------------------------------------------------ UI
    def _build_hplc_ui(self):
        # 2D map + 3D view below the chromatogram
        self.pda_panel = gxv.GCxGCPanel(self.settings)
        self.pda_panel.baseline_s = 0.0
        self.pda_panel.pw.setLabel("bottom", "Retention time (min)")
        self.pda_panel.pw.setLabel("left", "Wavelength (nm)")
        self.pda_panel.scale.blockSignals(True)
        self.pda_panel.scale.setCurrentText(self.settings.value("hplc/scale", "Linear"))
        self.pda_panel.scale.blockSignals(False)
        self.pda_panel.scale.currentTextChanged.disconnect()
        self.pda_panel.scale.currentTextChanged.connect(self._map_scale_changed)
        self.pda_panel.btn_csv.setToolTip("Export the full time × wavelength table as CSV")
        self.pda_panel.btn_img.setToolTip("Export the 2D map as a high-resolution image")
        self.pda_panel.btn_model.setToolTip("Export a 3D model (GLB, FBX or STL) of the PDA data")
        self.pda_panel.btn_csv.clicked.connect(self.export_map_csv)
        self.pda_panel.btn_img.clicked.connect(self.export_map_image)
        self.pda_panel.btn_model.clicked.connect(self.export_map_model)
        # UV spectrum beside the map, sharing its wavelength axis (as on the instrument software)
        self.side_pw = pg.PlotWidget()
        self.side_pw.getPlotItem().hideButtons()
        self.side_pw.setMenuEnabled(False)
        self.side_pw.setMouseEnabled(False, False)
        self.side_pw.setBackground("w")
        self.side_pw.setLabel("bottom", "mAU")
        self.side_pw.getAxis("left").setWidth(34)
        self.side_pw.setMinimumWidth(150)
        self.side_pw.setMaximumWidth(260)
        self.side_pw.setYLink(self.pda_panel.vb)
        self.side_curve = self.side_pw.plot([], [], pen=pg.mkPen("#1f3b73", width=1.3))
        self.side_wline = pg.InfiniteLine(angle=0, pen=pg.mkPen((120, 120, 120), width=1, style=QtCore.Qt.DashLine))
        self.side_wline.hide()
        self.side_pw.addItem(self.side_wline, ignoreBounds=True)
        self.side_title = pg.TextItem("", color="#444", anchor=(1, 0))
        self.side_title.setParentItem(self.side_pw.getPlotItem().vb)
        self.side_pw.getPlotItem().vb.sigResized.connect(lambda *_: self._place_side_title())
        for ax in (self.pda_panel.pw.getAxis("bottom"), self.side_pw.getAxis("bottom")):
            ax.setHeight(42)
        pv = self.pda_panel.layout()
        for k in range(pv.count()):
            lay = pv.itemAt(k).layout()
            if lay is not None and lay.indexOf(self.pda_panel.pw) >= 0:
                lay.insertWidget(1, self.side_pw)
                lay.insertSpacing(2, 10)
                break
        self.pda_panel.hist.axis.setLabel("colour scale")
        self.pda_panel.sigClick.connect(self._map_click)
        self.pda_panel.sigRect.connect(self._map_rect)
        self.pda_panel.sigHover.connect(self._map_hover)
        self.pda3d = PDAView3D(self.pda_panel, self.settings)
        self.pda3d.sigPop.connect(self.toggle_3d_popout)
        self.win_pda3d = None
        self.map_split = QtWidgets.QTabWidget()          # 2D map | 3D view, tabs underneath
        self.map_split.setTabPosition(QtWidgets.QTabWidget.South)
        self.map_split.setDocumentMode(True)
        self.map_split.addTab(self.pda_panel, "2D map")
        self.map_split.addTab(self.pda3d, "3D view")
        self.map_split.setTabToolTip(1, "3D chromatogram: time × wavelength × absorbance")
        self.map_split.setCurrentIndex(1 if self.settings.value("hplc/3d", "false") == "true" else 0)
        self.map_split.currentChanged.connect(self._map_tab_changed)
        self.map_tline = pg.InfiniteLine(angle=90, pen=pg.mkPen((255, 255, 255, 200), width=1))
        self.map_wline = pg.InfiniteLine(angle=0, pen=pg.mkPen((255, 255, 255, 200), width=1,
                                                               style=QtCore.Qt.DashLine))
        for ln in (self.map_tline, self.map_wline):
            ln.setZValue(30)
            ln.hide()
            self.pda_panel.pw.addItem(ln, ignoreBounds=True)
        self._syncing = False
        self.chrom_vb.sigXRangeChanged.connect(lambda *_: self._sync_x(self.chrom_vb, self.pda_panel.vb))
        self.pda_panel.vb.sigXRangeChanged.connect(lambda *_: self._sync_x(self.pda_panel.vb, self.chrom_vb))
        # the map has its own colour scheme (rainbow by default, as on the instrument software)
        import colormaps as cmaps
        self._cmaps = cmaps
        pal = self.settings.value("hplc/palette", "Turbo")
        if pal not in cmaps.PRESETS:
            pal = "Turbo"
        self.pda_panel.pal.blockSignals(True)
        self.pda_panel.pal.currentTextChanged.disconnect()
        self.pda_panel.pal.setCurrentText(pal)
        self.pda_panel.pal.blockSignals(False)
        self.pda_panel.pal.currentTextChanged.connect(self._map_palette)
        self.pda_panel.palette_name = pal
        self.pda_panel.stops = cmaps.PRESETS[pal]
        self.pda_panel._apply_cmap()

        # top-right: PDA details, in the space above the spectrum (keeps the chromatogram over the map)
        self.pda_info = QtWidgets.QLabel()
        self.pda_info.setTextFormat(QtCore.Qt.RichText)
        self.pda_info.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)
        self.pda_info.setWordWrap(True)
        self.pda_info.setStyleSheet("QLabel{background:#f6f7f9;border:1px solid #d6d9de;padding:6px;"
                                    "font-size:11px;color:#333;}")
        self.pda_info.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Ignored)
        self.pda_info.setFixedWidth(200)
        self.pda_info.hide()
        top = QtWidgets.QWidget()
        th = QtWidgets.QHBoxLayout(top)
        th.setContentsMargins(0, 0, 0, 0)
        th.setSpacing(0)
        th.addWidget(self.chrom_stack, 1)
        th.addWidget(self.pda_info)
        main = self.centralWidget()
        self.upper = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        main.insertWidget(0, self.upper)
        self.upper.addWidget(top)
        self.upper.addWidget(self.map_split)
        # keep the chromatogram's plot area exactly over the map's
        self._align_timer = QtCore.QTimer(self)
        self._align_timer.setSingleShot(True)
        self._align_timer.setInterval(0)
        self._align_timer.timeout.connect(self._align_plots)
        for vb in (self.chrom_vb, self.pda_panel.vb):
            vb.sigResized.connect(self._align_timer.start)
        self.map_split.currentChanged.connect(lambda *_: self._align_timer.start())
        self.chrom_stack.currentChanged.connect(lambda *_: self._align_timer.start())
        self.upper.setChildrenCollapsible(False)
        self.upper.setSizes([260, 360])
        main.setSizes([600, 340])
        self.map_split.setVisible(False)

        # gradient overlay (right-hand %B axis)
        self.chk_grad = QtWidgets.QCheckBox("%B")
        self.chk_grad.setToolTip("Show the mobile-phase gradient (% B from the method's time programme)")
        self.chk_grad.setChecked(self.settings.value("hplc/grad", "true") == "true")
        self.chk_grad.toggled.connect(self._draw_gradient)
        self.chk_grad.setVisible(False)
        chrom_box = self.chrom_stack.widget(0)
        chrom_box.layout().itemAt(0).layout().insertWidget(1, self.chk_grad)
        self.grad_vb = pg.ViewBox()
        self.grad_vb.setMouseEnabled(False, False)
        self.grad_vb.setMenuEnabled(False)
        pi = self.chrom_pw.getPlotItem()
        pi.scene().addItem(self.grad_vb)
        pi.getAxis("right").linkToView(self.grad_vb)
        self.grad_vb.setXLink(pi.vb)
        self.grad_curve = pg.PlotDataItem([], [], pen=pg.mkPen(GRADIENT_COLOUR, width=1.2, style=QtCore.Qt.DashLine))
        self.grad_vb.addItem(self.grad_curve)
        self.grad_vb.setYRange(0, 105, padding=0)
        self.grad_vb.enableAutoRange(x=False, y=False)
        pi.vb.sigResized.connect(lambda *_: self.grad_vb.setGeometry(pi.vb.sceneBoundingRect()))
        self.legend = pg.LegendItem(offset=(-10, 8))
        self.legend.setParentItem(pi.vb)
        self.legend.hide()

        # analysis tabs
        k = self.tabs.indexOf(self.info)
        self.spectra_tab = SpectraTab(self)
        self.quant_tab = QuantTab(self)
        self.suit_tab = SuitabilityTab(self)
        self.tabs.insertTab(k, self.spectra_tab, "Spectra && purity")
        self.tabs.insertTab(k + 1, self.quant_tab, "Quantitation")
        self.tabs.insertTab(k + 2, self.suit_tab, "Suitability")
        self.tabs.currentChanged.connect(lambda *_: self._refresh_tools())
        self.info_method = None

        fm = self.menuBar().actions()[0].menu()
        acts = fm.actions()
        before = next((a for a in acts if a.text().startswith("Compare samples")), None)
        a1 = QtGui.QAction("Export 2D map CSV (time × wavelength)…", self)
        a1.triggered.connect(self.export_map_csv)
        a2 = QtGui.QAction("Export 2D map image…", self)
        a2.triggered.connect(self.export_map_image)
        a3 = QtGui.QAction("Export 3D model (GLB / FBX / STL)…", self)
        a3.triggered.connect(self.export_map_model)
        for a in (a1, a2, a3):
            fm.insertAction(before, a)
        for a in acts:
            if a.text().startswith("Export GCxGC"):
                a.setVisible(False)
        tb = self.findChildren(QtWidgets.QToolBar)[0]
        tb.addSeparator()
        act = tb.addAction("UV standards…", self.open_standards)
        act.setToolTip("Library of standard UV spectra (with retention times) to identify peaks")

    # ------------------------------------------------------------------ opening
    def open_dialog(self):
        start = self.settings.value("hplc_dir", os.path.expanduser("~"))
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open HPLC data", start,
            "HPLC data (*.lcd *.lcb *.dx *.ch *.uv);;Shimadzu LabSolutions (*.lcd *.lcb);;"
            "Agilent OpenLab (*.dx);;All files (*)")
        if fn:
            self.settings.setValue("hplc_dir", os.path.dirname(fn))
            self.open_path(fn)

    def open_cdf_dialog(self):
        start = self.settings.value("hplc_dir", os.path.expanduser("~"))
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Select an Agilent .D folder", start)
        if d:
            self.settings.setValue("hplc_dir", os.path.dirname(d))
            self.open_path(d)

    def open_path(self, path, prefer=None):
        path = os.path.abspath(path)
        low = path.lower()
        if os.path.isfile(path) and low.endswith((".ch", ".uv")):
            path = os.path.dirname(path)
            low = path.lower()
        if low.endswith(".lcb"):
            files = hplc.batch_files(path)
            if not files:
                QtWidgets.QMessageBox.warning(self, APP_NAME, "No data files (.lcd) from this batch were found in "
                                                              "the batch file's folder.")
                return
            if len(files) > 1:
                r = QtWidgets.QMessageBox.question(
                    self, APP_NAME, f"This batch has {len(files)} data files in its folder.\n\n"
                                    f"Open them side by side in the comparison window (up to 5)?\n"
                                    f"(No opens just the first one here.)")
                if r == QtWidgets.QMessageBox.Yes:
                    self.sigCompare.emit(files[:5])
            path = files[0]
        if self.hd is None or self._hd_path != path:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                hd = hplc.read_any(path)
            except Exception as e:
                QtWidgets.QApplication.restoreOverrideCursor()
                QtWidgets.QMessageBox.critical(self, APP_NAME, f"Could not read {path}\n\n{e}\n\n"
                                                               f"{traceback.format_exc(limit=3)}")
                return
            QtWidgets.QApplication.restoreOverrideCursor()
            new_file = True
            self.hd, self._hd_path = hd, path
        else:
            new_file = False
        srcs = self.hd.sources()
        keys = [k for k, _ in srcs]
        if prefer not in keys:
            saved = self.settings.value("hplc/source", "pda")
            prefer = saved if saved in keys else keys[0]
        run = hplc.make_run(self.hd, prefer)
        same_file = self.d_path == path and not new_file
        self.run, self.d_path = run, path
        self.settings.setValue(self._fold_key(), "0|0")          # never treat HPLC data as GCxGC
        self._add_recent(path)
        self.src_combo.blockSignals(True)
        self.src_combo.clear()
        for k, lab in srcs:
            self.src_combo.addItem(lab, k)
        self.src_combo.setCurrentIndex(keys.index(prefer))
        self.src_combo.setEnabled(len(srcs) > 1)
        self.src_combo.blockSignals(False)
        if isinstance(run, hplc.UVRun) and (not same_file or not self._eic_masses()):
            if not self._eic_masses() or new_file:
                self.eic_edit.setText(f"{run.default_wl:g}")
            if new_file:
                self.eic_tol.setValue(run.default_bw)
        self._after_load(run, same_file)
        self._set_map()
        self._draw_gradient()
        self._refresh_tools()

    def _source_changed(self, i):
        if self.d_path and i >= 0 and self.hd is not None:
            key = self.src_combo.itemData(i)
            self.settings.setValue("hplc/source", key)
            self.open_path(self.d_path, prefer=key)

    # ------------------------------------------------------------------ detector mode / info
    def _uv_run(self):
        return isinstance(self.run, hplc.UVRun)

    def _apply_detector_mode(self):
        super()._apply_detector_mode()
        uv = self._uv_run()
        self.trace_combo.blockSignals(True)
        if uv:
            if self.trace_combo.count() != 2 or self.trace_combo.itemText(1) != "Max plot":
                self.trace_combo.clear()
                self.trace_combo.addItems(["Wavelength", "Max plot"])
        else:
            self.trace_combo.clear()
            self.trace_combo.addItem(self.run.trace_name if self.run else "Signal")
        self.trace_combo.blockSignals(False)
        self.trace_combo.setEnabled(uv)
        self.eic_edit.setEnabled(uv)
        self.eic_tol.setEnabled(uv)
        lab = self.run.signal_label if self.run else "Absorbance (mAU)"
        self.chrom_pw.setLabel("left", lab)
        if self.run is not None and not uv:
            u = self.run.metadata.get("signal_unit", "")
            det = self.run.metadata.get("hplc_detector", "")
            name = {"UV": "Absorbance", "RI": "Refractive index", "FLD": "Fluorescence"}.get(det, "Signal")
            self.chrom_pw.setLabel("left", f"{name} ({u})" if u else name)
        for b in getattr(self.spectra_tab, "uv_buttons", []) if hasattr(self, "spectra_tab") else []:
            b.setEnabled(uv)

    def _fill_info(self):
        super()._fill_info()
        if self.hd is None or self.run is None:
            return
        lines = self.info.toPlainText().splitlines()
        lines = [ln for ln in lines if not ln.startswith(("m/z range", "Scans:", "Scan rate", "spectrum_kind:",
                                                          "signal_unit:", "hplc_detector:", "signal:"))]
        r = self.run
        extra = [f"Points:     {r.n_scans}  ({1 / np.median(np.diff(r.times * 60)):.2f} per second)"
                 if r.n_scans > 1 else ""]
        if self._uv_run():
            extra.append(f"Wavelengths: {r.wl.min():.1f}–{r.wl.max():.1f} nm ({r.wl.size} diodes, "
                         f"≈{np.median(np.diff(r.wl)):.2f} nm apart)")
            sat = float(np.max(r.A))
            if sat >= 2000:
                bad = r.wl[np.max(r.A, axis=0) >= 0.98 * sat]
                extra.append(f"Note: absorbance reaches {sat / 1000:g} AU"
                             + (f" ({bad.min():.0f}–{bad.max():.0f} nm)" if bad.size else "")
                             + " – above ~1.5 AU the response is no longer linear (Beer–Lambert)")
        if self.hd.method:
            extra += ["", "Method"] + ["  " + m for m in self.hd.method]
        self.info.setPlainText("\n".join(lines + extra))

    # ------------------------------------------------------------------ traces
    def _wavelengths(self):
        return [w for w in self._eic_masses() if 100 <= w <= 1100]

    def _eic_entered(self):
        if self.run is None or not self._uv_run():
            return
        if self._wavelengths():
            if self.trace_combo.currentIndex() != 0:
                self.trace_combo.setCurrentIndex(0)
            else:
                self._update_trace()

    def _trace_changed(self, _):
        if self._uv_run() and self.trace_combo.currentIndex() == 0 and not self._wavelengths():
            self.eic_edit.setFocus()
            self.status.showMessage("Type a wavelength in nm and press Enter (or click the 2D map).", 6000)
        self._update_trace()

    @staticmethod
    def _wl_key(w, bw):
        return f"{w:g} nm (bw {bw:g} nm)"

    def _current_trace(self):
        r = self.run
        if not isinstance(r, hplc.UVRun):
            return r.trace_name, r.tic
        bw = self.eic_tol.value()
        if self.trace_combo.currentIndex() == 1:
            return "Max plot (≥210 nm)", r.max_plot()
        wls = self._wavelengths() or [r.default_wl]
        return self._wl_key(wls[0], bw), r.chromatogram(wls[0], bw)

    def _trace_signal(self, key):
        if key == self.trace_key:
            return self.trace_y
        r = self.run
        if not isinstance(r, hplc.UVRun):
            return r.tic
        if key.startswith("Max plot"):
            return r.max_plot()
        m = re.match(r"([\d.]+) nm \(bw ([\d.]+) nm\)", key)
        if m:
            return r.chromatogram(float(m.group(1)), float(m.group(2)))
        return r.tic

    def _switch_to_trace(self, key):
        if key == self.trace_key or not self._uv_run():
            return
        if key.startswith("Max plot"):
            self.trace_combo.setCurrentIndex(1)
            return
        m = re.match(r"([\d.]+) nm \(bw ([\d.]+) nm\)", key)
        if m:
            self.eic_tol.blockSignals(True)
            self.eic_tol.setValue(float(m.group(2)))
            self.eic_tol.blockSignals(False)
            self.eic_edit.setText(m.group(1))
            if self.trace_combo.currentIndex() != 0:
                self.trace_combo.setCurrentIndex(0)
            else:
                self._update_trace()

    def _trace_tag(self):
        return self._safe(self.trace_key.replace(" nm (bw ", "nm_bw").replace(" nm)", "nm"))

    def _update_trace(self, reset_view=False):
        super()._update_trace(reset_view)
        for it in self.overlay_items:
            self.chrom_pw.removeItem(it)
        self.overlay_items = []
        self.legend.clear()
        self.legend.hide()
        if self.run is None:
            return
        if self._uv_run() and self.trace_combo.currentIndex() == 0:
            wls = self._wavelengths()
            if len(wls) > 1:
                bw = self.eic_tol.value()
                self.legend.addItem(self.chrom_curve, f"{wls[0]:g} nm")
                for k, w in enumerate(wls[1:]):
                    col = OVERLAY_COLOURS[k % len(OVERLAY_COLOURS)]
                    c = self.chrom_pw.plot(self.run.times, self.run.chromatogram(w, bw),
                                           pen=pg.mkPen(col, width=1.1))
                    self.overlay_items.append(c)
                    self.legend.addItem(c, f"{w:g} nm")
                self.legend.show()
                if self.chrom_vb.auto_y:
                    self.chrom_vb.fit_y()
            wl = wls[0] if wls else None
            if wl is not None and self.grid is not None:
                self.map_wline.setValue(wl)
                self.map_wline.show()
                self.side_wline.setValue(wl)
                self.side_wline.show()
            else:
                self.map_wline.hide()
                self.side_wline.hide()
        else:
            self.map_wline.hide()
            self.side_wline.hide()
        if self.grid is not None:
            self._update_pda_info()
        self._refresh_tools()

    def _chrom_yrange(self, x0, x1):
        r = super()._chrom_yrange(x0, x1)
        if r is None:
            return r
        lo, hi = r
        for c in self.overlay_items:
            x, y = c.getData()
            if x is None or not len(x):
                continue
            m = (x >= x0) & (x <= x1)
            if m.any():
                lo, hi = min(lo, float(y[m].min())), max(hi, float(y[m].max()))
        return lo, hi

    def _overlays(self):
        """[(label, y, colour)] of the extra wavelengths shown."""
        out = []
        for k, c in enumerate(self.overlay_items):
            x, y = c.getData()
            w = self._wavelengths()[k + 1]
            out.append((f"{w:g} nm", y, OVERLAY_COLOURS[k % len(OVERLAY_COLOURS)]))
        return out

    def export_chrom_image(self):
        if self.run is None:
            return
        fn, opts, use_view = self._image_target("chrom", f"{self.run.name} – {self.trace_key}",
                                                f"{self.run.name}_{self._trace_tag()}")
        if not fn:
            return
        xlim = tuple(self.chrom_vb.viewRange()[0]) if use_view else None
        peaks = [p for p in self.peaks if p.trace_key == self.trace_key]
        sec = None
        if self.chk_grad.isVisible() and self.chk_grad.isChecked() and self.hd and self.hd.gradient:
            gt, gy = zip(*self.hd.gradient)
            sec = ("Mobile phase B (%)", np.array(gt), np.array(gy), GRADIENT_COLOUR)
        try:
            labels = [(p.rt_apex, ya, txt, p.label_pos, p.label_manual)
                      for _, p, ya, txt in self._visible_peak_labels()]
            ov = self._overlays()
            px.chromatogram_figure(fn, self.run.times, self.trace_y, xlim=xlim, peaks=peaks,
                                   ylabel=self.chrom_pw.getPlotItem().getAxis("left").labelText or "Signal",
                                   peak_labels=labels, overlays=ov,
                                   main_label=f"{self._wavelengths()[0]:g} nm" if ov else None, secondary=sec,
                                   **opts)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self, APP_NAME, f"Export failed:\n{e}")
            return
        self._done(fn)

    # ------------------------------------------------------------------ gradient
    def _draw_gradient(self, *_):
        if hasattr(self, "_align_timer"):
            self._align_timer.start()
        g = self.hd.gradient if self.hd is not None else []
        self.chk_grad.setVisible(bool(g))
        self.settings.setValue("hplc/grad", str(self.chk_grad.isChecked()).lower())
        pi = self.chrom_pw.getPlotItem()
        if g and self.chk_grad.isChecked():
            t, b = (np.array(v, float) for v in zip(*g))
            if self.run is not None:
                end = float(self.run.times[-1])
                if t[-1] < end:
                    t, b = np.append(t, end), np.append(b, b[-1])
                elif t[-1] > end:
                    bend = float(np.interp(end, t, b))
                    keep = t < end
                    t, b = np.append(t[keep], end), np.append(b[keep], bend)
            self.grad_curve.setData(t, b)
            pi.showAxis("right")
            pi.getAxis("right").setLabel("% B", color=GRADIENT_COLOUR)
            self.grad_vb.setGeometry(pi.vb.sceneBoundingRect())
        else:
            self.grad_curve.setData([], [])
            pi.hideAxis("right")

    # ------------------------------------------------------------------ 2D map / 3D
    def _set_map(self):
        uv = self._uv_run()
        self.map_split.setVisible(uv)
        if not uv:
            self.grid = None
            self._align_timer.start()
            return
        r = self.run
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            self.grid = PDAGrid(r.times, r.wl, r.A)
            self.pda_panel.title.setText(f"{r.name}   ·   time × wavelength (mAU)")
            self.pda_panel.set_data(r.tic, self.grid.M, self.grid, reset_view=False)
            x0, x1, y0, y1 = self.grid.extent
            self.pda_panel.vb.set_full(x0, x1, y0, y1)
            self.pda_panel.vb.setYRange(y0, y1, padding=0)
            self.pda_panel.vb.setXRange(*self.chrom_vb.viewRange()[0], padding=0)
            self._map_levels()
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if self.sel_idx.size:
            self.map_tline.setValue(float(r.times[int(self.sel_idx[0])]))
            self.map_tline.show()
        self._update_side_spectrum()
        self._update_pda_info()
        self._align_timer.start()

    def _map_levels(self):
        """Colour range that isn't swamped by the detector's saturated region below ~200 nm."""
        p = self.pda_panel
        if p.T is None or self.grid is None:
            return
        m = self.grid.wlu >= 220
        T = p.T[:, m] if m.any() else p.T
        lo = float(np.nanpercentile(T, 5))
        hi = float(np.nanpercentile(T, 99.5))      # strong peaks saturate rather than wash the rest out
        p.hist.setLevels(lo, hi if hi > lo else lo + 1)

    def _sync_x(self, src, dst):
        if self._syncing or not self.map_split.isVisible():
            return
        self._syncing = True
        try:
            x0, x1 = src.viewRange()[0]
            dst.setXRange(x0, x1, padding=0)
        finally:
            self._syncing = False

    def _map_palette(self, name):
        if name not in self._cmaps.PRESETS:
            if name == self._cmaps.CUSTOM:
                self.pda_panel.set_stops(self.pda_panel.custom_stops, custom=False)
            return
        self.settings.setValue("hplc/palette", name)
        self.pda_panel.palette_name = name
        self.pda_panel.stops = self._cmaps.PRESETS[name]
        self.pda_panel._apply_cmap()

    def _map_scale_changed(self, name):
        self.settings.setValue("hplc/scale", name)
        if self.pda_panel.y is not None:
            self.pda_panel._compute(keep_levels=False)
            self._map_levels()

    def _map_tab_changed(self, i):
        on = i == 1
        self.settings.setValue("hplc/3d", str(on).lower())
        if on:
            self.pda3d.schedule()

    def toggle_3d_popout(self):
        """Pop the PDA 3D view out into its own window, or dock it back under the map."""
        if not hasattr(self, "pda3d"):
            return
        if self.win_pda3d is None:
            self.pda3d.drop_view()
            k = self.map_split.indexOf(self.pda3d)
            if k >= 0:
                self.map_split.removeTab(k)
            ph = QtWidgets.QWidget()
            pl = QtWidgets.QVBoxLayout(ph)
            lab = QtWidgets.QLabel("The 3D view is in its own window.")
            lab.setAlignment(QtCore.Qt.AlignCenter)
            btn = QtWidgets.QPushButton("Dock it back here")
            btn.clicked.connect(self.toggle_3d_popout)
            pl.addStretch(1)
            pl.addWidget(lab)
            pl.addWidget(btn, 0, QtCore.Qt.AlignCenter)
            pl.addStretch(1)
            self.map_split.insertTab(1, ph, "3D view")
            self.win_pda3d = view3d.Pop3DWindow(f"3D view - {self.run.name if self.run else ''}")
            self.win_pda3d.lay.addWidget(self.pda3d)
            self.win_pda3d.closed.connect(self._dock_pda3d)
            self.pda3d.show()
            self.pda3d.btn_pop.setText("Dock")
            self.win_pda3d.show()
            self.pda3d.restore_view()
            self.pda3d.schedule()
            self.map_split.setCurrentIndex(0)
        else:
            self.win_pda3d.close()                     # -> _dock_pda3d

    def _dock_pda3d(self):
        if self.win_pda3d is None:
            return
        w, self.win_pda3d = self.win_pda3d, None
        self.pda3d.drop_view()
        ph = self.map_split.widget(1)
        self.map_split.removeTab(1)
        if ph is not None:
            ph.deleteLater()
        self.map_split.insertTab(1, self.pda3d, "3D view")
        self.map_split.setTabToolTip(1, "3D chromatogram: time × wavelength × absorbance")
        self.pda3d.btn_pop.setText("Pop out")
        self.map_split.setCurrentIndex(1)
        self.pda3d.restore_view()
        self.pda3d.schedule()
        w.deleteLater()

    def closeEvent(self, e):
        if getattr(self, "win_pda3d", None) is not None:
            self.win_pda3d.closed.disconnect()
            self.win_pda3d.close()
            self.win_pda3d = None
        super().closeEvent(e)

    # ------------------------------------------------------------------ alignment
    @staticmethod
    def _vb_x(pw, vb):
        r = vb.sceneBoundingRect()
        port = pw.viewport()
        a = port.mapToGlobal(pw.mapFromScene(r.topLeft()))
        b = port.mapToGlobal(pw.mapFromScene(r.bottomRight()))
        return a.x(), b.x()

    def _align_plots(self):
        """Line up the chromatogram's plot area with the 2D map below it (same left and right edges)."""
        cl, cr = self.chrom_pw.getAxis("left"), self.chrom_pw.getAxis("right")
        ml = self.pda_panel.pw.getAxis("left")
        aligned = self.grid is not None and self.map_split.isVisible() and self.map_split.currentIndex() == 0 \
            and self.chrom_stack.currentIndex() == 0 and self.isVisible()
        self.pda_info.setVisible(aligned)
        if not aligned:
            cl.setWidth(None)
            ml.setWidth(None)
            cr.setWidth(None)
            return
        base = 62
        if not (self.chrom_pw.isVisible() and self.pda_panel.pw.isVisible()) \
                or self.chrom_vb.width() < 40 or self.pda_panel.vb.width() < 40:
            return                            # not laid out yet: measuring now gives nonsense widths
        c0, c1 = self._vb_x(self.chrom_pw, self.chrom_vb)
        m0, m1 = self._vb_x(self.pda_panel.pw, self.pda_panel.vb)
        wl_c = cl.fixedWidth or base
        wl_m = ml.fixedWidth or base
        d = c0 - m0                       # > 0: chromatogram starts further right
        if d > 0:
            wl_m, wl_c = wl_m + d, wl_c
        elif d < 0:
            wl_c = wl_c - d
        low = min(wl_c, wl_m) - base      # shrink back towards the base width
        wl_c = min(base + 120, max(base, wl_c - low))
        wl_m = min(base + 120, max(base, wl_m - low))
        cl.setWidth(int(wl_c))
        ml.setWidth(int(wl_m))
        # right edge: the box above the spectrum takes up the difference.  Worked out from absolute
        # positions (not step by step) and kept within limits, so it can never push the window wider.
        top = self.pda_info.parentWidget()
        r_top = top.mapToGlobal(QtCore.QPoint(top.width(), 0)).x()
        cs = self.chrom_stack
        inner = cs.mapToGlobal(QtCore.QPoint(cs.width(), 0)).x() - c1      # chromatogram's own right margin
        w = int(round(r_top - m1 - inner))
        w = max(120, min(420, w))
        if abs(w - self.pda_info.width()) >= 1:
            self.pda_info.setFixedWidth(w)

    def _update_pda_info(self):
        if self.grid is None or self.run is None:
            return
        r = self.run
        wls = self._wavelengths() if self.trace_combo.currentIndex() == 0 else []
        bw = self.eic_tol.value()
        det = getattr(getattr(self.hd, "pda", None), "detector", "") or "PDA"
        rows = [("Detector", det),
                ("Range", f"{r.wl.min():.0f}–{r.wl.max():.0f} nm"),
                ("Resolution", f"{np.median(np.diff(r.wl)):.2f} nm"),
                ("Sampling", f"{np.median(np.diff(r.times * 60)):.3g} s"),
                ("Chromatogram", ", ".join(f"{w:g}" for w in wls) + f" nm (bw {bw:g} nm)" if wls
                 else "max plot (≥210 nm)")]
        if self.sel_idx.size:
            i0, i1 = int(self.sel_idx[0]), int(self.sel_idx[-1])
            t = r.times
            rows.append(("Spectrum", f"{t[i0]:.3f} min" if i0 == i1 else f"{t[i0]:.3f}–{t[i1]:.3f} min"))
            mz, ab = getattr(self, "cur_spec", (np.zeros(0), np.zeros(0)))
            if mz.size:
                lm = self._uv_maxima(mz, ab, 3)
                if lm:
                    rows.append(("λmax", ", ".join(f"{mz[j]:.0f}" for j in sorted(lm, key=lambda j: mz[j]))
                                 + " nm"))
        self.pda_info.setText("<b>PDA data</b><table cellspacing=0 cellpadding=1>" + "".join(
            f"<tr><td style='color:#666;padding-right:6px'>{a}</td><td>{b}</td></tr>" for a, b in rows)
            + "</table>")

    def _update_side_spectrum(self):
        if self.grid is None:
            self.side_curve.setData([], [])
            return
        mz, ab = getattr(self, "cur_spec", (np.zeros(0), np.zeros(0)))
        if not mz.size:
            self.side_curve.setData([], [])
            self.side_title.setText("")
            return
        self.side_curve.setData(ab, mz, connect="all")
        ok = mz >= 205
        top = float(ab[ok].max()) if ok.any() else float(ab.max())
        lo = min(0.0, float(ab[ok].min()) if ok.any() else 0.0)
        self.side_pw.getPlotItem().vb.setXRange(lo, top * 1.08 if top > 0 else 1, padding=0)
        i0 = int(self.sel_idx[0]) if self.sel_idx.size else 0
        self.side_title.setText(f"{self.run.times[i0]:.2f} min")
        self._place_side_title()

    def _place_side_title(self):
        vb = self.side_pw.getPlotItem().vb
        self.side_title.setPos(vb.width() - 4, 2)

    def _refresh_spectrum(self, *a, **k):
        super()._refresh_spectrum(*a, **k)
        if hasattr(self, "side_pw"):
            self._update_side_spectrum()
            self._update_pda_info()

    def _map_click(self, x, y):
        if self.run is None or self.grid is None:
            return
        self.select_scans(self.run.scan_at(x))
        w = float(round(y))
        rest = [v for v in self._wavelengths()[1:] if v != w]
        self.eic_edit.setText(", ".join(f"{v:g}" for v in [w] + rest))
        self._eic_entered()
        self.status.showMessage(f"{x:.3f} min, {w:g} nm – spectrum below, chromatogram at {w:g} nm above", 5000)

    def _map_rect(self, x0, y0, x1, y1, finished):
        if self.run is None or self.grid is None:
            return
        if not finished:
            self.pda_panel.show_drag(x0, y0, x1, y1)
            return
        self.pda_panel.hide_drag()
        i0, i1 = self.run.scan_at(min(x0, x1)), self.run.scan_at(max(x0, x1))
        self.select_scans(i0, i1)

    def _map_hover(self, x, y):
        if self.run is None or self.grid is None:
            return
        j, r = self.grid.pixel(x, y)
        self.status.showMessage(f"{x:.3f} min   ·   {y:.1f} nm   ·   {self.grid.M[j, r]:.2f} mAU")

    def select_scans(self, i0, i1=None):
        super().select_scans(i0, i1)
        if self.grid is not None and self.run is not None:
            i1 = i0 if i1 is None else i1
            t = self.run.times
            self.map_tline.setValue(float(t[int(i0)]))
            self.map_tline.show()
            w = (self._wavelengths() or [self.run.default_wl])[0]
            self.pda3d.set_marker(float(t[int(i0)]), w)

    def export_map_csv(self):
        if self.grid is None:
            QtWidgets.QMessageBox.information(self, APP_NAME, "The 2D map needs PDA / DAD data (all wavelengths).")
            return
        fn = self._save_name("Export time × wavelength table", f"{self.run.name}_PDA_3D.csv", "CSV (*.csv)")
        if not fn:
            return
        r = self.run
        import csv
        with open(fn, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Time (min) \\ Wavelength (nm)"] + [f"{x:.2f}" for x in r.wl])
            for t, row in zip(r.times, r.A):
                w.writerow([f"{t:.4f}"] + [f"{v:.3f}" for v in row])
        self._done(fn)

    def export_map_image(self):
        if self.grid is None:
            QtWidgets.QMessageBox.information(self, APP_NAME, "The 2D map needs PDA / DAD data (all wavelengths).")
            return
        fn, opts, use_view = self._image_target("2d", f"{self.run.name} – PDA (time × wavelength)",
                                                f"{self.run.name}_PDA_map",
                                                extras=[("with_traces", "Chromatogram above and spectrum at the "
                                                         "side, as on screen", True)])
        if not fn:
            return
        (xa, xb), (ya, yb) = self.pda_panel.vb.viewRange()
        lo, hi = self.pda_panel.levels()
        opts.pop("show_blobs", None)
        hl = [(w, f"{w:g} nm") for w in self._wavelengths()] if self.trace_combo.currentIndex() == 0 else []
        zl = {"sqrt": "√absorbance", "log": "log₁₀(1 + absorbance)"}.get(self.pda_panel.scale_name,
                                                                            "Absorbance (mAU)")
        if opts.pop("with_traces", False):
            mz, ab = getattr(self, "cur_spec", (np.zeros(0), np.zeros(0)))
            i0 = int(self.sel_idx[0]) if self.sel_idx.size else None
            wls = self._wavelengths()
            ov = []
            if self.trace_combo.currentIndex() == 0 and len(wls) > 1:
                bw = self.eic_tol.value()
                ov = [(f"{w:g} nm", self.run.chromatogram(w, bw), OVERLAY_COLOURS[k % len(OVERLAY_COLOURS)])
                      for k, w in enumerate(wls[1:])]
            tl = self.trace_key.replace(" (bw ", ", bw ").replace(" nm)", " nm")
            try:
                px.pda_figure(fn, self.pda_panel.Mdisp, self.grid.extent, self.run.times, self.trace_y, mz, ab,
                              xlim=(xa, xb) if use_view else None, ylim=(ya, yb) if use_view else None,
                              cmap=self.pda_panel.mpl_cmap(), scale=self.pda_panel.scale_name, levels=(lo, hi),
                              chrom_label=self.chrom_pw.getAxis("left").labelText or "Absorbance (mAU)",
                              trace_label=(f"{wls[0]:g} nm" if ov else tl), overlays=ov,
                              spec_label=(f"{self.run.times[i0]:.2f} min" if i0 is not None and mz.size else ""),
                              hlines=hl, vline=float(self.run.times[i0]) if i0 is not None else None,
                              zlabel=zl, **opts)
            except Exception as e:
                QtWidgets.QMessageBox.critical(self, APP_NAME, f"Export failed:\n{e}")
                return
            self._done(fn)
            return
        try:
            px.gcxgc_figure(fn, self.pda_panel.Mdisp, self.grid.extent, xlim=(xa, xb) if use_view else None,
                            ylim=(ya, yb) if use_view else None, cmap=self.pda_panel.mpl_cmap(),
                            scale=self.pda_panel.scale_name, levels=(lo, hi),
                            xlabel="Retention time (min)", ylabel="Wavelength (nm)",
                            zlabel={"sqrt": "√absorbance", "log": "log₁₀(1 + absorbance)"}.get(
                                self.pda_panel.scale_name, "Absorbance (mAU)"), hlines=hl, **opts)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self, APP_NAME, f"Export failed:\n{e}")
            return
        self._done(fn)

    def export_map_model(self):
        if self.grid is None or self.pda_panel.T is None:
            QtWidgets.QMessageBox.information(self, APP_NAME, "3D models need PDA / DAD data (all wavelengths).")
            return
        dlg = gv.Model3DDialog(self, self.settings)
        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return
        o = dlg.options()
        ext = {"glb": ".glb", "fbx": ".fbx", "stl": ".stl"}[o["fmt"]]
        stem = f"{self.run.name}_PDA_3D"
        fn = self._save_name("Save 3D model", stem + ext, {"glb": "glTF binary (*.glb)", "fbx": "FBX (*.fbx)",
                                                          "stl": "STL (*.stl)"}[o["fmt"]])
        if not fn:
            return
        if not fn.lower().endswith(ext):
            fn += ext
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            stl = o["fmt"] == "stl"
            width_m = o["width"] / 1000.0 if stl else o["width"]
            m, info = view3d.region_mesh(self.pda_panel, full=o["full"], max1=o["max1"], max2=o["max2"],
                                         width=width_m, stretched=o["stretched"], match_screen=o["match"],
                                         watertight=stl, height_scale=o["height"])
            name = self._safe(stem)
            data = me.to_glb(m, name, APP_NAME) if o["fmt"] == "glb" else \
                me.to_fbx(m, name, APP_NAME) if o["fmt"] == "fbx" else me.to_stl(m, name)
            with open(fn, "wb") as fh:
                fh.write(data)
        except Exception as e:
            QtWidgets.QApplication.restoreOverrideCursor()
            QtWidgets.QMessageBox.critical(self, APP_NAME, f"3D export failed:\n{e}")
            return
        QtWidgets.QApplication.restoreOverrideCursor()
        self.status.showMessage(f"Saved {fn}", 8000)

    # ------------------------------------------------------------------ analysis tabs
    def _redraw_peaks(self):
        super()._redraw_peaks()
        self._refresh_tools()

    def _refresh_tools(self):
        if not hasattr(self, "spectra_tab"):
            return
        w = self.tabs.currentWidget()
        for tab in (self.spectra_tab, self.quant_tab, self.suit_tab):
            tab.dirty = True
        if w in (self.spectra_tab, self.quant_tab, self.suit_tab):
            QtCore.QTimer.singleShot(0, w.refresh_if_dirty)

    def trace_peaks(self):
        """(index, peak) of the peaks integrated on the trace shown, in retention order."""
        return sorted(((k, p) for k, p in enumerate(self.peaks) if p.trace_key == self.trace_key),
                      key=lambda kp: kp[1].rt_apex)

    def selected_peak(self):
        """The peak selected in the Peaks table (or None)."""
        if self.sel_peak is not None and 0 <= self.sel_peak < len(self.peaks):
            return self.sel_peak, self.peaks[self.sel_peak]
        return None

    def standards(self):
        if self.std_lib is None:
            self.std_lib = ht.StandardsLibrary()
        return self.std_lib

    def open_standards(self):
        StandardsDialog(self).exec()
        self._refresh_tools()

    def report_sources(self):
        out = super().report_sources()
        if self.run is None:
            return out
        out = [(lab.replace("mass spectrum", "UV spectrum"), kind, fn) for lab, kind, fn in out]
        if self.grid is not None:
            out.insert(1, ("the 2D map (time × wavelength)", "image", self.export_map_image))
        if self.spectra_tab.table.rowCount():
            out.append(("the peak spectra / purity table", "table", self.spectra_tab.copy_table))
        if self.quant_tab.cal().points:
            out.append(("the calibration table", "table", self.quant_tab.copy_cal))
            out.append(("the calibration curve", "image", self.quant_tab.export_image))
        if self.quant_tab.cal().results:
            out.append(("the quantitation results", "table", self.quant_tab.copy_results))
        if self.suit_tab.table.rowCount():
            out.append(("the system suitability table", "table", self.suit_tab.copy_table))
        if self.hd is not None and self.hd.method:
            out.append(("the method summary", "text", self.copy_method))
        return out

    def copy_method(self):
        if self.hd is None:
            return
        lines = [f"Sample: {self.hd.meta.get('sample', self.hd.name)}"] + self.hd.method
        tables.copy_text("\n".join(lines))

    HINT_1D = ("Drag on the chromatogram in Integrate mode to integrate a peak, or use Auto-integrate. "
               "Click the 2D map to see the spectrum at that time and the chromatogram at that wavelength.")

    def show_help(self):
        QtWidgets.QMessageBox.information(self, "HPLC", """
<b>Opening data</b>: Shimadzu LabSolutions .lcd files (or a .lcb batch file – its samples open side by side
in the comparison window), Agilent ChemStation / OpenLab .D folders and .dx files.
<i>Data</i> chooses the PDA / DAD 3D data or a single channel (a UV wavelength, refractive index …).<br><br>
<b>Chromatograms</b>: type one or more wavelengths (e.g. <i>220, 254, 280</i>) and a bandwidth; the first is the
one integrated, the others are overlaid. <i>Max plot</i> shows the highest absorbance at each time.
<i>%B</i> overlays the gradient from the method.<br><br>
<b>2D map and 3D view</b>: time across, wavelength up, colour = absorbance. Click the map for the spectrum at that
time and the chromatogram at that wavelength; drag across it to average the spectrum over a time range.<br><br>
<b>Spectra</b>: click the chromatogram (Spectrum mode) for the UV spectrum; λmax values are labelled.
Double-click the spectrum to plot the chromatogram at that wavelength.<br><br>
<b>Peaks</b>: Integrate mode (drag across a peak) or <i>Auto-integrate</i>. Then:
<ul><li><i>Spectra &amp; purity</i> – λmax, peak purity, match against your UV standards, wavelength ratios</li>
<li><i>Quantitation</i> – build a calibration from standards and calculate unknown concentrations</li>
<li><i>Suitability</i> – retention factor, plate number, tailing, resolution and S/N</li></ul>
""")


# =============================================================================
class _ToolTab(QtWidgets.QWidget):
    def __init__(self, win: HPLCWindow):
        super().__init__()
        self.win = win
        self.dirty = True

    def refresh_if_dirty(self):
        if self.dirty and self.isVisible():
            self.dirty = False
            try:
                self.refresh()
            except Exception:
                traceback.print_exc()

    def refresh(self):
        pass

    def _table(self, headers):
        t = QtWidgets.QTableWidget(0, len(headers))
        t.setHorizontalHeaderLabels(headers)
        t.verticalHeader().hide()
        t.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        t.horizontalHeader().setStretchLastSection(True)
        return t

    @staticmethod
    def _rows(t):
        h = [t.horizontalHeaderItem(j).text() for j in range(t.columnCount())]
        rows = [[(t.item(i, j).text() if t.item(i, j) else "") for j in range(t.columnCount())]
                for i in range(t.rowCount())]
        return h, rows


def _f(v, fmt="{:.2f}"):
    return "" if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else fmt.format(v)


# ----------------------------------------------------------------------------- spectra & purity
class SpectraTab(_ToolTab):
    def __init__(self, win):
        super().__init__(win)
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(4, 4, 4, 4)
        h = QtWidgets.QHBoxLayout()
        h.addWidget(QtWidgets.QLabel("Ratio"))
        self.w1 = QtWidgets.QDoubleSpinBox()
        self.w2 = QtWidgets.QDoubleSpinBox()
        for sp, key, d in ((self.w1, "hplc/r1", 254), (self.w2, "hplc/r2", 280)):
            sp.setRange(190, 900)
            sp.setDecimals(0)
            sp.setSuffix(" nm")
            sp.setValue(float(win.settings.value(key, d)))
            sp.valueChanged.connect(lambda val, k=key: (self.win.settings.setValue(k, val), self.refresh()))
        h.addWidget(self.w1)
        h.addWidget(QtWidgets.QLabel("/"))
        h.addWidget(self.w2)
        h.addStretch(1)
        v.addLayout(h)
        self.hint = QtWidgets.QLabel()
        self.hint.setWordWrap(True)
        self.hint.setStyleSheet("color:#555;")
        v.addWidget(self.hint)
        self.table = self._table(["#", "RT (min)", "λmax (nm)", "Purity", "Verdict", "Ratio", "Best standard",
                                  "Match", "ΔRT (min)"])
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.table.doubleClicked.connect(lambda *_: self.show_spectra())
        v.addWidget(self.table, 1)
        g = QtWidgets.QGridLayout()
        btns = [("Show spectra", "One peak: up-slope, apex and down-slope spectra (purity check).\n"
                                 "Several peaks: their apex spectra overlaid, with similarities", self.show_spectra),
                ("Save as standard…", "Save the selected peak's apex spectrum and retention time as a UV standard",
                 self.save_standard),
                ("UV standards…", "Browse, import, export or delete UV standards", self.win.open_standards),
                ("Copy for report", "Copy the table", self.copy_table)]
        self.uv_buttons = []
        for k, (txt, tip, fn) in enumerate(btns):
            b = QtWidgets.QPushButton(txt)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            g.addWidget(b, k // 2, k % 2)
            if k < 2:
                self.uv_buttons.append(b)
        v.addLayout(g)
        self.cache = {}

    def _peak_at(self, row):
        it = self.table.item(row, 0)
        if it is None:
            return None
        k = it.data(QtCore.Qt.UserRole)
        return (k, self.win.peaks[k]) if k is not None and k < len(self.win.peaks) else None

    def refresh(self):
        win = self.win
        t = self.table
        t.setRowCount(0)
        self.cache = {}
        if win.run is None:
            self.hint.setText("Open HPLC data and integrate some peaks.")
            return
        peaks = win.trace_peaks()
        uv = win._uv_run()
        chans = [c for c in (win.hd.channels if win.hd else []) if c.detector == "UV"]
        self.w1.setEnabled(uv)
        self.w2.setEnabled(uv)
        if uv:
            self.hint.setText("Purity compares the spectra on the up- and down-slope of each peak with the apex "
                              "(1.000 = identical shape). Match = similarity to the best UV standard.")
            self.table.setColumnHidden(2, False)
            self.table.setColumnHidden(3, False)
            self.table.setColumnHidden(4, False)
            self.table.setHorizontalHeaderItem(
                5, QtWidgets.QTableWidgetItem(f"A{self.w1.value():g}/A{self.w2.value():g}"))
        else:
            for c in (2, 3, 4, 6, 7, 8):
                self.table.setColumnHidden(c, True)
            if len(chans) >= 2:
                self.hint.setText(f"Dual-wavelength ratio: peak area at {chans[0].wavelength:g} nm ÷ area at "
                                  f"{chans[1].wavelength:g} nm over the same time window. A pure compound gives "
                                  f"the same ratio as its standard.")
                self.table.setHorizontalHeaderItem(
                    5, QtWidgets.QTableWidgetItem(f"Area {chans[0].wavelength:g}/{chans[1].wavelength:g} nm"))
            else:
                self.hint.setText("Spectra need PDA / DAD data. With a dual-wavelength detector the area ratio "
                                  "of the two channels is shown here.")
                self.table.setColumnHidden(5, True)
        if not peaks:
            if win.run is not None:
                self.hint.setText(self.hint.text() + "\n\nIntegrate peaks first (Integrate mode or Auto-integrate).")
            return
        lib = win.standards() if uv else None
        if uv:
            for c in (6, 7, 8):
                self.table.setColumnHidden(c, not lib.items)
        t.setRowCount(len(peaks))
        for row, (k, p) in enumerate(peaks):
            vals = [str(k + 1), f"{p.rt_apex:.3f}", "", "", "", "", "", "", ""]
            colour = None
            if uv:
                pu = ht.purity(win.run, p, win.trace_y)
                self.cache[k] = pu
                vals[2] = ", ".join(f"{x:.0f}" for x in pu["lambda_max"])
                vals[3] = _f(pu["index"], "{:.4f}")
                vals[4] = pu["verdict"]
                colour = {"pure": "#1e8449", "probably pure": "#9a7d0a", "possible co-elution": "#c0392b"}.get(
                    pu["verdict"])
                a1 = win.run.chromatogram(self.w1.value(), 4)[p.i0:p.i1 + 1]
                a2 = win.run.chromatogram(self.w2.value(), 4)[p.i0:p.i1 + 1]
                j = int(np.argmax(win.trace_y[p.i0:p.i1 + 1]))
                vals[5] = _f(a1[j] / a2[j] if a2[j] else float("nan"), "{:.3f}")
                if lib.items:
                    hits = lib.search(win.run.wl, pu["apex_spec"], p.rt_apex)
                    if hits:
                        s, sim, drt = hits[0]
                        vals[6], vals[7] = s.name, f"{sim:.4f}"
                        vals[8] = _f(drt, "{:+.2f}")
            elif len(chans) >= 2:
                areas = []
                for c in chans[:2]:
                    q = integ.integrate(c.times, c.y, p.t_start, p.t_end, "r", p.baseline, 0)
                    areas.append(q.area if q else float("nan"))
                vals[5] = _f(areas[0] / areas[1] if areas[1] else float("nan"), "{:.3f}")
            for j, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if j == 0:
                    it.setData(QtCore.Qt.UserRole, k)
                if j == 4 and colour:
                    it.setForeground(QtGui.QColor(colour))
                t.setItem(row, j, it)

    def _selected(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        out = [self._peak_at(r) for r in rows]
        return [x for x in out if x is not None]

    def show_spectra(self):
        win = self.win
        if not win._uv_run():
            win.status.showMessage("Spectra need PDA / DAD data", 4000)
            return
        sel = self._selected()
        if not sel and win.selected_peak():
            sel = [win.selected_peak()]
        if not sel:
            win.status.showMessage("Select a peak in the table first", 4000)
            return
        SpectraDialog(win, sel, self.cache).exec()

    def save_standard(self):
        win = self.win
        if not win._uv_run():
            return
        sel = self._selected() or ([win.selected_peak()] if win.selected_peak() else [])
        if len(sel) != 1:
            win.status.showMessage("Select one peak to save as a standard", 4000)
            return
        k, p = sel[0]
        pu = self.cache.get(k) or ht.purity(win.run, p, win.trace_y)
        name, ok = QtWidgets.QInputDialog.getText(self, "Save UV standard", "Compound name:", text=p.note or "")
        if not ok or not name.strip():
            return
        method = (win.hd.meta.get("method") if win.hd else "") or ""
        win.standards().add(name.strip(), p.rt_apex, win.run.wl, pu["apex_spec"],
                            source=f"{win.run.name} @ {p.rt_apex:.3f} min", method=method)
        if not p.note:
            p.note = name.strip()
            win._fill_peak_table()
        win.status.showMessage(f"Saved {name} as a UV standard (λmax {', '.join(f'{x:.0f}' for x in pu['lambda_max'])} nm,"
                               f" RT {p.rt_apex:.2f} min)", 6000)
        self.refresh()

    def copy_table(self):
        h, rows = self._rows(self.table)
        keep = [j for j in range(len(h)) if not self.table.isColumnHidden(j)]
        tables.copy_table([h[j] for j in keep], [[r[j] for j in keep] for r in rows],
                          f"Peak spectra – {self.win.run.name if self.win.run else ''}")


class SpectraDialog(QtWidgets.QDialog):
    def __init__(self, win, sel, cache):
        super().__init__(win)
        self.setWindowTitle("Peak spectra")
        self.resize(820, 560)
        v = QtWidgets.QVBoxLayout(self)
        pw = pg.PlotWidget()
        pw.setBackground("w")
        pw.setLabel("bottom", "Wavelength (nm)")
        pw.setLabel("left", "Normalised absorbance")
        pw.addLegend(offset=(-10, 10))
        v.addWidget(pw, 1)
        info = QtWidgets.QLabel()
        info.setWordWrap(True)
        info.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        v.addWidget(info)
        r = win.run
        wl = r.wl
        m = wl >= ht.MIN_WL

        def norm(s):
            mx = np.max(s[m]) if m.any() else np.max(s)
            return s / mx if mx else s
        self.curves = []
        if len(sel) == 1:
            k, p = sel[0]
            pu = cache.get(k) or ht.purity(r, p, win.trace_y)
            for key, lab, col, style in (("up_spec", f"up-slope {r.times[pu['up_i']]:.3f} min", "#2E86C1",
                                          QtCore.Qt.DashLine),
                                         ("apex_spec", f"apex {r.times[pu['apex_i']]:.3f} min", "#000000",
                                          QtCore.Qt.SolidLine),
                                         ("down_spec", f"down-slope {r.times[pu['down_i']]:.3f} min", "#C0392B",
                                          QtCore.Qt.DashLine)):
                pw.plot(wl, norm(pu[key]), pen=pg.mkPen(col, width=1.6, style=style), name=lab)
            txt = (f"<b>Peak {k + 1}</b> at {p.rt_apex:.3f} min · λmax {', '.join(f'{x:.0f}' for x in pu['lambda_max'])}"
                   f" nm<br>Similarity to the apex: up-slope {pu['up']:.4f}, down-slope {pu['down']:.4f} → "
                   f"<b>{pu['verdict']}</b>")
            lib = win.standards()
            hits = lib.search(wl, pu["apex_spec"], p.rt_apex) if lib.items else []
            if hits:
                s, sim, drt = hits[0]
                sw = np.asarray(s.wl, float)
                ss = np.asarray(s.spectrum, float)
                mm = sw >= ht.MIN_WL
                mx = ss[mm].max() if mm.any() else ss.max()
                pw.plot(sw, ss / mx if mx else ss, pen=pg.mkPen("#27AE60", width=1.4, style=QtCore.Qt.DotLine),
                        name=f"standard: {s.name}")
                txt += "<br>Best UV standards: " + "; ".join(
                    f"{h.name} {sim_:.4f}" + (f" (RT {d:+.2f} min)" if d is not None else "") for h, sim_, d in hits[:3])
            txt += ("<br><span style='color:#666'>Spectra are baseline-corrected (spectra at the peak start and end) "
                    "and scaled to their maximum above 210 nm, so only their shapes are compared.</span>")
            info.setText(txt)
        else:
            specs = []
            for n, (k, p) in enumerate(sel):
                pu = cache.get(k) or ht.purity(r, p, win.trace_y)
                specs.append((k, p, pu["apex_spec"]))
                pw.plot(wl, norm(pu["apex_spec"]), pen=pg.mkPen(OVERLAY_COLOURS[n % len(OVERLAY_COLOURS)], width=1.5),
                        name=f"peak {k + 1} ({p.rt_apex:.2f} min)")
            rows = []
            for a in specs:
                rows.append(f"peak {a[0] + 1}: " + ", ".join(
                    f"{ht.similarity(wl, a[2], wl, b[2]):.3f}" for b in specs))
            info.setText("<b>Similarity of the apex spectra</b> (1.000 = same shape)<br>" + "<br>".join(rows))
        pw.setXRange(max(wl.min(), 200), wl.max(), padding=0.01)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close)
        b = bb.addButton("Save image…", QtWidgets.QDialogButtonBox.ActionRole)
        b.clicked.connect(lambda: self._save(pw))
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def _save(self, pw):
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save image", "peak_spectra.png", "PNG (*.png)")
        if fn:
            from pyqtgraph.exporters import ImageExporter
            ex = ImageExporter(pw.getPlotItem())
            ex.parameters()["width"] = 2400
            ex.export(fn)


class StandardsDialog(QtWidgets.QDialog):
    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.lib = win.standards()
        self.setWindowTitle("UV standards")
        self.resize(820, 520)
        v = QtWidgets.QVBoxLayout(self)
        lab = QtWidgets.QLabel(f"Standard UV spectra with retention times, used to suggest what each peak is. "
                               f"Saved on this computer ({self.lib.path}). Export / Import to share a set with a "
                               f"class or another computer.")
        lab.setWordWrap(True)
        lab.setStyleSheet("color:#555;")
        v.addWidget(lab)
        split = QtWidgets.QSplitter()
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Name", "RT (min)", "λmax (nm)", "Method", "From"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._show)
        split.addWidget(self.table)
        self.pw = pg.PlotWidget()
        self.pw.setBackground("w")
        self.pw.setLabel("bottom", "Wavelength (nm)")
        split.addWidget(self.pw)
        split.setSizes([480, 340])
        v.addWidget(split, 1)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close)
        for txt, fn in (("Delete", self._delete), ("Import…", self._import), ("Export…", self._export)):
            bb.addButton(txt, QtWidgets.QDialogButtonBox.ActionRole).clicked.connect(fn)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self._fill()

    def _fill(self):
        t = self.table
        t.setRowCount(len(self.lib.items))
        for i, s in enumerate(self.lib.items):
            lm = ht.lambda_max(s.wl, s.spectrum)
            for j, val in enumerate([s.name, f"{s.rt:.3f}", ", ".join(f"{x:.0f}" for x in lm), s.method, s.source]):
                t.setItem(i, j, QtWidgets.QTableWidgetItem(val))
        t.resizeColumnsToContents()

    def _show(self):
        self.pw.clear()
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        for n, r in enumerate(rows):
            s = self.lib.items[r]
            sw, ss = np.asarray(s.wl, float), np.asarray(s.spectrum, float)
            m = sw >= ht.MIN_WL
            mx = ss[m].max() if m.any() else ss.max()
            self.pw.plot(sw, ss / mx if mx else ss, pen=pg.mkPen(OVERLAY_COLOURS[n % len(OVERLAY_COLOURS)], width=1.5))

    def _delete(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)
        if not rows:
            return
        if QtWidgets.QMessageBox.question(self, APP_NAME, f"Delete {len(rows)} standard(s)?") != \
                QtWidgets.QMessageBox.Yes:
            return
        for r in rows:
            self.lib.remove(r)
        self._fill()
        self.pw.clear()

    def _import(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Import UV standards", "", "UV standards (*.json)")
        if fn:
            try:
                n = self.lib.import_file(fn)
            except Exception as e:
                QtWidgets.QMessageBox.critical(self, APP_NAME, str(e))
                return
            self._fill()
            QtWidgets.QMessageBox.information(self, APP_NAME, f"Added {n} standard(s).")

    def _export(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        items = [self.lib.items[r] for r in rows] or None
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export UV standards", "uv_standards.json",
                                                      "UV standards (*.json)")
        if fn:
            self.lib.export_file(fn, items)


# ----------------------------------------------------------------------------- quantitation
class QuantTab(_ToolTab):
    def __init__(self, win):
        super().__init__(win)
        self.cals: dict[str, ht.Calibration] = {}
        self._load()
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(4, 4, 4, 4)
        h = QtWidgets.QHBoxLayout()
        h.addWidget(QtWidgets.QLabel("Compound"))
        self.comp = QtWidgets.QComboBox()
        self.comp.setMinimumContentsLength(12)
        self.comp.currentIndexChanged.connect(lambda *_: self._show_cal())
        h.addWidget(self.comp, 1)
        for txt, fn, tip in (("New…", self._new, "Start a calibration for another compound"),
                             ("Rename…", self._rename, ""), ("Delete", self._delete, "Delete this calibration")):
            b = QtWidgets.QToolButton()
            b.setText(txt)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            h.addWidget(b)
        v.addLayout(h)
        h = QtWidgets.QHBoxLayout()
        h.addWidget(QtWidgets.QLabel("Unit"))
        self.unit = QtWidgets.QLineEdit()
        self.unit.setMaximumWidth(70)
        self.unit.editingFinished.connect(self._settings_changed)
        h.addWidget(self.unit)
        self.resp = QtWidgets.QComboBox()
        self.resp.addItems(["Peak area", "Peak height"])
        self.resp.currentIndexChanged.connect(self._settings_changed)
        h.addWidget(self.resp)
        self.origin = QtWidgets.QCheckBox("Through origin")
        self.origin.toggled.connect(self._settings_changed)
        h.addWidget(self.origin)
        h.addStretch(1)
        v.addLayout(h)
        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        top = QtWidgets.QWidget()
        tv = QtWidgets.QVBoxLayout(top)
        tv.setContentsMargins(0, 0, 0, 0)
        self.std_table = QtWidgets.QTableWidget(0, 5)
        self.std_table.setHorizontalHeaderLabels(["Use", "Standard (sample)", "Conc.", "Response", "RT (min)"])
        self.std_table.verticalHeader().hide()
        self.std_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.std_table.horizontalHeader().setStretchLastSection(True)
        self.std_table.itemChanged.connect(self._std_edited)
        tv.addWidget(self.std_table, 1)
        self.fit_lbl = QtWidgets.QLabel()
        self.fit_lbl.setWordWrap(True)
        self.fit_lbl.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        tv.addWidget(self.fit_lbl)
        split.addWidget(top)
        self.pw = pg.PlotWidget()
        self.pw.setBackground("w")
        self.pw.setMinimumHeight(120)
        split.addWidget(self.pw)
        self.res_table = QtWidgets.QTableWidget(0, 6)
        self.res_table.setHorizontalHeaderLabels(["Sample", "RT (min)", "Response", "Dilution", "Concentration", "Note"])
        self.res_table.verticalHeader().hide()
        self.res_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.res_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.res_table.horizontalHeader().setStretchLastSection(True)
        split.addWidget(self.res_table)
        split.setSizes([200, 160, 140])
        v.addWidget(split, 1)
        g = QtWidgets.QGridLayout()
        btns = [("Add selected peak as standard…", "Use the peak selected in the Peaks tab as a calibration "
                                                   "standard; you'll be asked for its concentration",
                 self.add_standard),
                ("Quantify selected peak", "Calculate the concentration of the peak selected in the Peaks tab",
                 self.quantify),
                ("Remove standard", "Remove the selected standard", self.remove_standard),
                ("Clear results", "", self.clear_results),
                ("Export…", "Save the calibration and results as Excel / CSV", self.export_tables),
                ("Curve image…", "Save the calibration curve as an image", self.export_image)]
        for k, (txt, tip, fn) in enumerate(btns):
            b = QtWidgets.QPushButton(txt)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            g.addWidget(b, k // 2, k % 2)
        v.addLayout(g)
        hint = QtWidgets.QLabel("Open each standard in turn, select its peak (Peaks tab) and add it with its "
                                "concentration. Then open the samples and quantify their peaks. Calibrations are "
                                "kept on this computer until you delete them.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#555;")
        v.addWidget(hint)
        self._fill_compounds()

    # storage
    def _load(self):
        raw = self.win.settings.value("hplc/calibrations", "") or ""
        try:
            data = json.loads(raw) if raw else {}
            self.cals = {k: ht.Calibration.from_json(v) for k, v in data.items()}
        except Exception:
            self.cals = {}
        if not self.cals:
            self.cals = {"Compound 1": ht.Calibration("Compound 1")}

    def _save(self):
        self.win.settings.setValue("hplc/calibrations", json.dumps({k: c.to_json() for k, c in self.cals.items()}))

    def cal(self) -> ht.Calibration:
        name = self.comp.currentText() if hasattr(self, "comp") else ""
        return self.cals.get(name) or next(iter(self.cals.values()))

    def _fill_compounds(self, select=None):
        self.comp.blockSignals(True)
        self.comp.clear()
        self.comp.addItems(list(self.cals))
        if select:
            self.comp.setCurrentText(select)
        else:
            last = self.win.settings.value("hplc/cal_current", "")
            if last in self.cals:
                self.comp.setCurrentText(last)
        self.comp.blockSignals(False)
        self._show_cal()

    def _new(self):
        name, ok = QtWidgets.QInputDialog.getText(self, "New calibration", "Compound name:")
        if ok and name.strip():
            self.cals[name.strip()] = ht.Calibration(name.strip(), unit=self.cal().unit)
            self._save()
            self._fill_compounds(name.strip())

    def _rename(self):
        old = self.comp.currentText()
        name, ok = QtWidgets.QInputDialog.getText(self, "Rename", "Compound name:", text=old)
        if ok and name.strip() and name.strip() != old:
            c = self.cals.pop(old)
            c.compound = name.strip()
            self.cals[name.strip()] = c
            self._save()
            self._fill_compounds(name.strip())

    def _delete(self):
        old = self.comp.currentText()
        if QtWidgets.QMessageBox.question(self, APP_NAME, f"Delete the calibration for {old}?") != \
                QtWidgets.QMessageBox.Yes:
            return
        self.cals.pop(old, None)
        if not self.cals:
            self.cals = {"Compound 1": ht.Calibration("Compound 1")}
        self._save()
        self._fill_compounds()

    def _settings_changed(self, *_):
        c = self.cal()
        c.unit = self.unit.text().strip() or "mg/L"
        c.response = "height" if self.resp.currentIndex() == 1 else "area"
        c.through_origin = self.origin.isChecked()
        self._save()
        self._show_cal(keep_controls=True)

    def _std_edited(self, item):
        c = self.cal()
        r = item.row()
        if r >= len(c.points):
            return
        if item.column() == 0:
            c.points[r].use = item.checkState() == QtCore.Qt.Checked
        elif item.column() == 2:
            try:
                c.points[r].conc = float(item.text())
            except ValueError:
                return
        self._save()
        self._show_cal(keep_controls=True)

    # display
    def _show_cal(self, keep_controls=False):
        c = self.cal()
        self.win.settings.setValue("hplc/cal_current", c.compound)
        if not keep_controls:
            for w in (self.unit, self.resp, self.origin):
                w.blockSignals(True)
            self.unit.setText(c.unit)
            self.resp.setCurrentIndex(1 if c.response == "height" else 0)
            self.origin.setChecked(c.through_origin)
            for w in (self.unit, self.resp, self.origin):
                w.blockSignals(False)
        t = self.std_table
        t.blockSignals(True)
        t.setRowCount(len(c.points))
        t.setHorizontalHeaderItem(2, QtWidgets.QTableWidgetItem(f"Conc. ({c.unit})"))
        t.setHorizontalHeaderItem(3, QtWidgets.QTableWidgetItem("Area" if c.response == "area" else "Height"))
        for i, p in enumerate(c.points):
            use = QtWidgets.QTableWidgetItem()
            use.setFlags(QtCore.Qt.ItemIsUserCheckable | QtCore.Qt.ItemIsEnabled)
            use.setCheckState(QtCore.Qt.Checked if p.use else QtCore.Qt.Unchecked)
            t.setItem(i, 0, use)
            for j, val in ((1, p.sample), (2, f"{p.conc:g}"), (3, f"{p.response:.4g}"), (4, f"{p.rt:.3f}")):
                it = QtWidgets.QTableWidgetItem(val)
                if j != 2:
                    it.setFlags(it.flags() & ~QtCore.Qt.ItemIsEditable)
                t.setItem(i, j, it)
        t.blockSignals(False)
        f = c.fit()
        if f is None:
            self.fit_lbl.setText("Add at least two standards to fit a calibration line.")
        else:
            a, b, r2, n, syx = f
            lod, loq = c.lod_loq()
            eq = f"response = {a:.5g} × conc" + ("" if c.through_origin else f" {'+' if b >= 0 else '−'} {abs(b):.5g}")
            self.fit_lbl.setText(f"<b>{eq}</b> &nbsp; R² = {r2:.5f} &nbsp; (n = {n})<br>"
                                 f"LOD ≈ {lod:.3g} {c.unit}, LOQ ≈ {loq:.3g} {c.unit} "
                                 f"<span style='color:#666'>(3.3 and 10 × residual SD ÷ slope)</span>"
                                 + ("<br><span style='color:#c0392b'>R² below 0.995 – check the standards</span>"
                                    if r2 < 0.995 else ""))
        self._plot()
        rt = self.res_table
        rt.setRowCount(len(c.results))
        rt.setHorizontalHeaderItem(4, QtWidgets.QTableWidgetItem(f"Concentration ({c.unit})"))
        for i, res in enumerate(c.results):
            for j, key in enumerate(("sample", "rt", "response", "dilution", "conc", "flag")):
                val = res.get(key, "")
                if isinstance(val, float):
                    val = f"{val:.3f}" if key == "rt" else f"{val:.4g}"
                it = QtWidgets.QTableWidgetItem(str(val))
                if key == "flag" and val:
                    it.setForeground(QtGui.QColor("#c0392b"))
                rt.setItem(i, j, it)

    def _plot(self):
        c = self.cal()
        pw = self.pw
        pw.clear()
        pw.setLabel("bottom", f"Concentration ({c.unit})")
        pw.setLabel("left", "Peak area (mAU·s)" if c.response == "area" else "Peak height (mAU)")
        used = [p for p in c.points if p.use]
        off = [p for p in c.points if not p.use]
        if used:
            pw.plot([p.conc for p in used], [p.response for p in used], pen=None, symbol="o", symbolSize=8,
                    symbolBrush="#2E86C1", symbolPen="#1B4F72")
        if off:
            pw.plot([p.conc for p in off], [p.response for p in off], pen=None, symbol="o", symbolSize=8,
                    symbolBrush=None, symbolPen="#999999")
        f = c.fit()
        xs = [p.conc for p in c.points] + [r.get("raw", 0) for r in c.results if isinstance(r.get("raw"), float)]
        if f is not None and xs:
            a, b = f[0], f[1]
            x = np.array([0, max(xs) * 1.05])
            pw.plot(x, a * x + b, pen=pg.mkPen("#C0392B", width=1.4))
        if c.results:
            pts = [(r["raw"], r["response"]) for r in c.results if isinstance(r.get("raw"), float)]
            if pts:
                pw.plot([p[0] for p in pts], [p[1] for p in pts], pen=None, symbol="x", symbolSize=10,
                        symbolPen=pg.mkPen("#27AE60", width=2))

    # actions
    def _peak_response(self, p):
        return p.height if self.cal().response == "height" else p.area

    def _selected_peak(self):
        sp = self.win.selected_peak()
        if sp is None:
            peaks = self.win.trace_peaks()
            name = self.cal().compound.lower()
            match = [kp for kp in peaks if kp[1].note.strip().lower() == name]
            if len(match) == 1:
                return match[0]
            self.win.status.showMessage("Select the peak in the Peaks tab first (or give it the compound's name "
                                        "as its note)", 6000)
            return None
        return sp

    def add_standard(self):
        sp = self._selected_peak()
        if sp is None:
            return
        k, p = sp
        c = self.cal()
        conc, ok = QtWidgets.QInputDialog.getDouble(
            self, "Calibration standard", f"Concentration of {c.compound} in {self.win.run.name} ({c.unit}):",
            0.0, 0.0, 1e12, 6)
        if not ok:
            return
        c.points.append(ht.CalPoint(sample=self.win.run.name, conc=conc, response=float(self._peak_response(p)),
                                    rt=p.rt_apex))
        if p.height > 1500:
            self.win.status.showMessage("This peak is above 1.5 AU – the detector may not be linear here", 8000)
        if not p.note:
            p.note = c.compound
            self.win._fill_peak_table()
        self._save()
        self._show_cal()

    def remove_standard(self):
        rows = sorted({i.row() for i in self.std_table.selectedIndexes()}, reverse=True)
        c = self.cal()
        for r in rows:
            if r < len(c.points):
                del c.points[r]
        self._save()
        self._show_cal()

    def quantify(self):
        sp = self._selected_peak()
        if sp is None:
            return
        k, p = sp
        c = self.cal()
        if c.fit() is None:
            QtWidgets.QMessageBox.information(self, APP_NAME, "Add at least two calibration standards first.")
            return
        dil = 1.0
        try:
            dil = float(self.win.hd.meta.get("dilution_factor", 1.0)) if self.win.hd else 1.0
        except (TypeError, ValueError):
            pass
        dil, ok = QtWidgets.QInputDialog.getDouble(
            self, "Dilution factor", "Dilution factor of this sample (the result is multiplied by it):", dil, 1e-6,
            1e9, 4)
        if not ok:
            return
        resp = float(self._peak_response(p))
        conc, flag = c.quantify(resp, dil)
        if p.height > 1500:
            flag = (flag + "; " if flag else "") + "peak above 1.5 AU (non-linear?)"
        raw = (resp - (c.fit()[1])) / c.fit()[0]
        c.results.append({"sample": self.win.run.name, "rt": p.rt_apex, "response": resp, "dilution": dil,
                          "conc": conc, "flag": flag, "raw": float(raw)})
        if not p.note:
            p.note = c.compound
            self.win._fill_peak_table()
        self._save()
        self._show_cal()
        self.win.status.showMessage(f"{c.compound} in {self.win.run.name}: {conc:.4g} {c.unit}"
                                    + (f" ({flag})" if flag else ""), 8000)

    def clear_results(self):
        self.cal().results.clear()
        self._save()
        self._show_cal()

    def _cal_rows(self):
        c = self.cal()
        h = ["Standard", f"Concentration ({c.unit})", "Area (mAU·s)" if c.response == "area" else "Height (mAU)",
             "RT (min)", "Used"]
        rows = [[p.sample, f"{p.conc:g}", f"{p.response:.5g}", f"{p.rt:.3f}", "yes" if p.use else "no"]
                for p in c.points]
        return h, rows

    def _res_rows(self):
        c = self.cal()
        h = ["Sample", "RT (min)", "Response", "Dilution", f"{c.compound} ({c.unit})", "Note"]
        rows = [[r["sample"], f"{r['rt']:.3f}", f"{r['response']:.5g}", f"{r['dilution']:g}", f"{r['conc']:.4g}",
                 r.get("flag", "")] for r in c.results]
        return h, rows

    def _fit_text(self):
        c = self.cal()
        f = c.fit()
        if f is None:
            return ""
        a, b, r2, n, _ = f
        lod, loq = c.lod_loq()
        return (f"Calibration for {c.compound}: response = {a:.5g} × conc + {b:.5g}, R² = {r2:.5f}, n = {n}, "
                f"LOD {lod:.3g} {c.unit}, LOQ {loq:.3g} {c.unit}")

    def copy_cal(self):
        h, rows = self._cal_rows()
        tables.copy_table(h, rows, f"Calibration – {self.cal().compound}", self._fit_text())

    def copy_results(self):
        h, rows = self._res_rows()
        tables.copy_table(h, rows, f"Quantitation – {self.cal().compound}", self._fit_text())

    def export_tables(self):
        h, rows = self._cal_rows()
        h2, rows2 = self._res_rows()
        allrows = [["Calibration standards"] + [""] * (len(h) - 1), h] + rows + [[""] * len(h)] + \
                  ([[self._fit_text()]] if self._fit_text() else []) + [[""] * len(h), ["Results"], h2] + rows2
        tables.export_table(self.win, self.win.settings, allrows[1], allrows[2:], [("Compound", self.cal().compound)],
                            f"calibration_{self.win._safe(self.cal().compound)}", sheet="Quantitation")

    def export_image(self):
        c = self.cal()
        if not c.points:
            return
        fn, opts, _ = self.win._image_target("cal", f"Calibration – {c.compound}",
                                             f"calibration_{self.win._safe(c.compound)}")
        if not fn:
            return
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        w, h = opts.get("width_mm", 120) / 25.4, opts.get("height_mm", 90) / 25.4
        font = opts.get("font", 9)
        fig, ax = plt.subplots(figsize=(w, h), constrained_layout=True)
        used = [p for p in c.points if p.use]
        ax.plot([p.conc for p in used], [p.response for p in used], "o", color="#2E86C1", ms=5, label="standards")
        f = c.fit()
        if f is not None:
            a, b, r2, n, _ = f
            xs = [p.conc for p in c.points]
            x = np.array([0, max(xs) * 1.05])
            ax.plot(x, a * x + b, "-", color="#C0392B", lw=1,
                    label=f"y = {a:.4g}x {'+' if b >= 0 else '−'} {abs(b):.4g}   R² = {r2:.4f}")
        pts = [(r["raw"], r["response"]) for r in c.results if isinstance(r.get("raw"), float)]
        if pts:
            ax.plot([q[0] for q in pts], [q[1] for q in pts], "x", color="#27AE60", ms=7, label="samples")
        ax.set_xlabel(f"{c.compound} ({c.unit})", fontsize=font)
        ax.set_ylabel("Peak area (mAU·s)" if c.response == "area" else "Peak height (mAU)", fontsize=font)
        ax.tick_params(labelsize=font - 1)
        ax.legend(fontsize=font - 1, frameon=False)
        if opts.get("title"):
            ax.set_title(opts["title"], fontsize=font, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.savefig(fn, dpi=opts.get("dpi", 600))
        plt.close(fig)
        self.win._done(fn)

    def refresh(self):
        self._show_cal(keep_controls=True)


# ----------------------------------------------------------------------------- system suitability
class SuitabilityTab(_ToolTab):
    def __init__(self, win):
        super().__init__(win)
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(4, 4, 4, 4)
        f = QtWidgets.QFormLayout()
        self.t0 = QtWidgets.QDoubleSpinBox()
        self.t0.setRange(0, 100)
        self.t0.setDecimals(3)
        self.t0.setSuffix(" min")
        self.t0.setSpecialValueText("not set")
        self.t0.setValue(float(win.settings.value("hplc/t0", 0)))
        self.t0.setToolTip("Column dead time t₀ (an unretained compound, or the first baseline disturbance) – "
                           "needed for the retention factor k and selectivity α")
        self.t0.valueChanged.connect(lambda val: (win.settings.setValue("hplc/t0", val), self.refresh()))
        f.addRow("Dead time t₀", self.t0)
        h = QtWidgets.QHBoxLayout()
        self.n_on = QtWidgets.QCheckBox("Noise from")
        self.n_on.setToolTip("Measure the baseline noise (peak-to-peak) in a quiet region; otherwise it is "
                             "estimated from the whole chromatogram")
        self.na = QtWidgets.QDoubleSpinBox()
        self.nb = QtWidgets.QDoubleSpinBox()
        for sp, d in ((self.na, 0.2), (self.nb, 0.8)):
            sp.setRange(0, 1000)
            sp.setDecimals(2)
            sp.setSuffix(" min")
            sp.setValue(d)
            sp.valueChanged.connect(lambda *_: self.refresh())
        self.n_on.toggled.connect(lambda *_: self.refresh())
        h.addWidget(self.n_on)
        h.addWidget(self.na)
        h.addWidget(QtWidgets.QLabel("to"))
        h.addWidget(self.nb)
        h.addStretch(1)
        f.addRow(h)
        v.addLayout(f)
        self.table = self._table(["#", "tR (min)", "k", "N (plates)", "w½ (min)", "Tailing", "Asymmetry",
                                  "Rs", "α", "S/N"])
        v.addWidget(self.table, 1)
        self.note = QtWidgets.QLabel()
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color:#555;")
        v.addWidget(self.note)
        g = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton("Copy for report")
        b.clicked.connect(self.copy_table)
        g.addWidget(b)
        b = QtWidgets.QPushButton("Export…")
        b.clicked.connect(self.export_table)
        g.addWidget(b)
        v.addLayout(g)

    def refresh(self):
        win = self.win
        t = self.table
        t.setRowCount(0)
        if win.run is None or win.trace_y is None:
            return
        peaks = [p for _, p in win.trace_peaks()]
        if not peaks:
            self.note.setText("Integrate peaks first (Integrate mode or Auto-integrate).")
            return
        rows, noise = ht.suitability(win.run.times, win.trace_y, peaks, t0=self.t0.value() or None,
                                     noise_window=(self.na.value(), self.nb.value()) if self.n_on.isChecked() else None)
        index = {id(p): k for k, p in enumerate(win.peaks)}
        t.setRowCount(len(rows))
        for i, r in enumerate(rows):
            vals = [str(index.get(id(r["peak"]), 0) + 1), f"{r['tR']:.3f}", _f(r["k"]), _f(r["N"], "{:.0f}"),
                    _f(r["w_half"], "{:.4f}"), _f(r["tailing"]), _f(r["asymmetry"]), _f(r["Rs"]), _f(r["alpha"], "{:.3f}"),
                    _f(r["SN"], "{:.0f}")]
            for j, val in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(val)
                bad = (j == 5 and r["tailing"] > 2) or (j == 7 and r["Rs"] < 1.5) or \
                      (j == 9 and r["SN"] < 10) or (j == 2 and r["k"] < 2 and not math.isnan(r["k"]))
                if bad:
                    it.setForeground(QtGui.QColor("#c0392b"))
                t.setItem(i, j, it)
        u = win._area_unit()
        self.note.setText(f"Noise (peak-to-peak) {noise:.3g} {u}. In red: tailing > 2, Rs < 1.5, S/N < 10 "
                          f"(LOQ ≈ S/N 10, LOD ≈ 3), k < 2.<br>N = 5.54 (tR/w½)²; tailing = W₅%/2f (USP); "
                          f"asymmetry = b/a at 10 %; Rs = 1.18 ΔtR/(w½₁ + w½₂); S/N = 2H/h(noise); "
                          f"k = (tR − t₀)/t₀; α = k₂/k₁.")
        self.note.setTextFormat(QtCore.Qt.RichText)

    def copy_table(self):
        h, rows = self._rows(self.table)
        tables.copy_table(h, rows, f"System suitability – {self.win.run.name if self.win.run else ''} "
                                   f"({self.win.trace_key})")

    def export_table(self):
        h, rows = self._rows(self.table)
        if not rows:
            return
        tables.export_table(self.win, self.win.settings, h, rows,
                            [("Run", self.win.run.name), ("Trace", self.win.trace_key),
                             ("Dead time t0 (min)", f"{self.t0.value():g}")],
                            f"{self.win.run.name}_suitability", sheet="Suitability")
