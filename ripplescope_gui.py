"""
ripplescope_gui.py
==================
RippleScope curation interface: look at detected ripples one at a time and
label them. All signal processing, drawing and label files are in
ripplescope_engine.py; this file is window, buttons and keyboard only.

Run
---
    python ripplescope_gui.py

Optional:  --mat <path>     open this .mat at start (default: the simulated example)
           --subject <name> open this subject first

Controls
--------
    left / right      previous / next event
    Home / End        first / last event
    1 2 3 4           SWR / Ripple ONLY / Doubt / NOT SWR
    5                 For Later
    Ctrl+O            open a .mat file
    Ctrl+S            save the current figure as PNG + SVG + PDF
    Ctrl+Shift+S      save the whole interface (window + figure) as an editable
                      SVG, plus a PNG of the same view
    go-to box         jump to any event

Labeling writes one row to output/<mat name>/classifications.csv and one PNG.

Ctrl+Shift+S writes output/<mat name>/interface/<event>_interface.svg. In that
file the buttons, menus and text boxes are vector shapes with real text, and the
figure is matplotlib's own vector drawing placed where the canvas sits, so every
part can be moved or retyped in Inkscape / Illustrator. Only the spectrogram
image stays a picture, as it is in every matplotlib SVG.
"""

import argparse
import io
import json
import re
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

from PySide6.QtCore import QBuffer, QIODevice, QPoint, QRect, QSize, Qt
from PySide6.QtGui import QKeySequence, QPainter, QShortcut
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QFileDialog,
                               QHBoxLayout, QLabel, QMainWindow, QMessageBox,
                               QPlainTextEdit, QPushButton, QScrollArea, QSpinBox,
                               QVBoxLayout, QWidget)

import ripplescope_engine as engine

STATE_FILE = Path.home() / ".ripplescope_state.json"

# Fonts used for the figure text inside the interface SVG. The text is written as
# real text (not outlines) so it can be retyped, which only works if the editing
# program has the font; matplotlib's default DejaVu Sans is not a Windows font.
SNAPSHOT_SANS_FONTS = ["Arial", "DejaVu Sans"]
SNAPSHOT_MONO_FONTS = ["Consolas", "DejaVu Sans Mono"]


class RippleScopeWindow(QMainWindow):

    def __init__(self, mat_path=None, subject=None):
        super().__init__()
        self.setWindowTitle("RippleScope")
        self.resize(1440, 1120)

        self.loader = None
        self.mat_path = None
        self.entries = []
        self.event_idx = 0
        self.current_data = None
        self.classifications = {}
        self.csv_path = None

        self._build_ui()
        self._install_shortcuts()

        restored = self._load_state()
        start_path = Path(mat_path) if mat_path else engine.INPUT_MAT_PATH
        if self.loader is None and start_path.exists():
            self._open_mat(start_path, subject=subject or restored.get("subject"),
                           event_idx=int(restored.get("event_idx", 0)))

    # ── UI ────────────────────────────────────────────────────────────────────
    def _build_ui(self):
        central = QWidget()
        root_layout = QVBoxLayout(central)

        top_row = QHBoxLayout()
        self.button_open = QPushButton("Open .mat")
        self.button_open.clicked.connect(self._on_open)
        top_row.addWidget(self.button_open)

        top_row.addWidget(QLabel("Subject:"))
        self.combo_subject = QComboBox()
        self.combo_subject.currentTextChanged.connect(self._on_selection_changed)
        top_row.addWidget(self.combo_subject)

        top_row.addWidget(QLabel("Condition:"))
        self.combo_condition = QComboBox()
        self.combo_condition.addItems(engine.SELECTABLE_CONDITIONS)
        self.combo_condition.currentTextChanged.connect(self._on_selection_changed)
        top_row.addWidget(self.combo_condition)

        top_row.addWidget(QLabel("View:"))
        self.combo_mode = QComboBox()
        self.combo_mode.addItems(engine.MODES)
        self.combo_mode.currentTextChanged.connect(lambda _: self._show_current())
        top_row.addWidget(self.combo_mode)

        self.label_counter = QLabel("-")
        self.label_counter.setStyleSheet("font-weight: bold;")
        top_row.addWidget(self.label_counter)

        self.check_auto_advance = QCheckBox("Auto-advance")
        self.check_auto_advance.setChecked(True)
        top_row.addWidget(self.check_auto_advance)
        root_layout.addLayout(top_row)

        self.text_inputs = QPlainTextEdit()
        self.text_inputs.setReadOnly(True)
        self.text_inputs.setMaximumHeight(96)
        self.text_inputs.setStyleSheet("font-family: Consolas, monospace; font-size: 11px;")
        self.text_inputs.setPlainText("No file open.")
        root_layout.addWidget(self.text_inputs)

        self.figure = Figure(figsize=(11.7, 8.8), facecolor="white")
        self.canvas = FigureCanvas(self.figure)
        # Below this size the panel titles of A1 and A2 touch; the scroll area
        # shows scroll bars instead of squeezing the figure further.
        self.canvas.setMinimumSize(1280, 820)
        self.scroll_area = QScrollArea()
        self.scroll_area.setWidgetResizable(True)
        self.scroll_area.setWidget(self.canvas)
        root_layout.addWidget(self.scroll_area, stretch=1)

        bottom_row = QHBoxLayout()
        self.button_first = QPushButton("|< First")
        self.button_first.clicked.connect(lambda: self._go_to(0))
        bottom_row.addWidget(self.button_first)

        self.button_previous = QPushButton("< Previous")
        self.button_previous.clicked.connect(lambda: self._step(-1))
        bottom_row.addWidget(self.button_previous)

        self.button_next = QPushButton("Next >")
        self.button_next.clicked.connect(lambda: self._step(1))
        bottom_row.addWidget(self.button_next)

        self.button_last = QPushButton("Last >|")
        self.button_last.clicked.connect(lambda: self._go_to(len(self.entries) - 1))
        bottom_row.addWidget(self.button_last)

        bottom_row.addSpacing(12)
        bottom_row.addWidget(QLabel("Go to:"))
        self.spin_go_to = QSpinBox()
        self.spin_go_to.setMinimum(1)
        self.spin_go_to.setMaximum(1)
        self.spin_go_to.valueChanged.connect(self._on_spin_changed)
        bottom_row.addWidget(self.spin_go_to)

        bottom_row.addSpacing(20)
        self.label_buttons = {}
        for label_name in engine.LABELS:
            button = QPushButton(label_name)
            button.setCheckable(True)
            button.setStyleSheet(
                f"QPushButton {{ background-color: {engine.LABEL_COLORS[label_name]}; "
                f"padding: 6px 14px; font-weight: bold; border: 1px solid #888; "
                f"border-radius: 4px; }}"
                f"QPushButton:checked {{ border: 2px solid black; }}")
            button.clicked.connect(lambda _=False, name=label_name: self._apply_label(name))
            bottom_row.addWidget(button)
            self.label_buttons[label_name] = button

        self.button_later = QPushButton(engine.LABEL_FOR_LATER)
        self.button_later.setStyleSheet(
            f"QPushButton {{ background-color: {engine.LABEL_COLORS[engine.LABEL_FOR_LATER]}; "
            f"padding: 6px 14px; border: 1px solid #888; border-radius: 4px; }}")
        self.button_later.clicked.connect(lambda: self._apply_label(engine.LABEL_FOR_LATER))
        bottom_row.addWidget(self.button_later)

        bottom_row.addSpacing(12)
        self.button_save = QPushButton("Save figure (PNG+SVG+PDF)")
        self.button_save.clicked.connect(self._on_save_figure)
        bottom_row.addWidget(self.button_save)

        self.button_save_interface = QPushButton("Save interface (SVG)")
        self.button_save_interface.setToolTip(
            "Whole window as an editable vector file (Ctrl+Shift+S)")
        self.button_save_interface.clicked.connect(self._on_save_interface)
        bottom_row.addWidget(self.button_save_interface)

        bottom_row.addStretch(1)
        root_layout.addLayout(bottom_row)

        self.setCentralWidget(central)
        self.statusBar().showMessage("Open a .mat to begin.")
        self._set_controls_enabled(False)

    def _install_shortcuts(self):
        def shortcut(key, function):
            QShortcut(QKeySequence(key), self).activated.connect(function)

        shortcut(Qt.Key.Key_Left, lambda: self._step(-1))
        shortcut(Qt.Key.Key_Right, lambda: self._step(1))
        shortcut(Qt.Key.Key_Home, lambda: self._go_to(0))
        shortcut(Qt.Key.Key_End, lambda: self._go_to(len(self.entries) - 1))
        shortcut(Qt.Key.Key_1, lambda: self._apply_label("SWR"))
        shortcut(Qt.Key.Key_2, lambda: self._apply_label("Ripple ONLY"))
        shortcut(Qt.Key.Key_3, lambda: self._apply_label("Doubt"))
        shortcut(Qt.Key.Key_4, lambda: self._apply_label("NOT SWR"))
        shortcut(Qt.Key.Key_5, lambda: self._apply_label(engine.LABEL_FOR_LATER))
        shortcut(QKeySequence("Ctrl+S"), self._on_save_figure)
        shortcut(QKeySequence("Ctrl+Shift+S"), self._on_save_interface)
        shortcut(QKeySequence("Ctrl+O"), self._on_open)

    def _set_controls_enabled(self, enabled):
        for widget in (self.button_first, self.button_previous, self.button_next,
                       self.button_last, self.button_later, self.button_save,
                       self.button_save_interface,
                       self.spin_go_to, self.check_auto_advance,
                       *self.label_buttons.values()):
            widget.setEnabled(enabled)

    # ── State ─────────────────────────────────────────────────────────────────
    def _load_state(self):
        if not STATE_FILE.exists():
            return {}
        try:
            state = json.loads(STATE_FILE.read_text())
        except (json.JSONDecodeError, OSError):
            return {}
        self.check_auto_advance.setChecked(bool(state.get("auto_advance", True)))
        if state.get("mode") in engine.MODES:
            self.combo_mode.setCurrentText(state["mode"])
        if state.get("condition") in engine.SELECTABLE_CONDITIONS:
            self.combo_condition.setCurrentText(state["condition"])
        return state

    def _save_state(self):
        state = {
            "mat_path": str(self.mat_path) if self.mat_path else None,
            "subject": self.combo_subject.currentText(),
            "condition": self.combo_condition.currentText(),
            "mode": self.combo_mode.currentText(),
            "event_idx": int(self.event_idx),
            "auto_advance": bool(self.check_auto_advance.isChecked()),
        }
        try:
            STATE_FILE.write_text(json.dumps(state, indent=2))
        except OSError:
            pass

    def closeEvent(self, event):
        self._save_state()
        if self.loader is not None:
            self.loader.close()
        super().closeEvent(event)

    # ── Opening ───────────────────────────────────────────────────────────────
    def _on_open(self):
        start_dir = str(self.mat_path.parent) if self.mat_path else str(
            engine.INPUT_MAT_PATH.parent)
        path, _ = QFileDialog.getOpenFileName(
            self, "Open all_subs_wave_data .mat", start_dir,
            "MAT files (*.mat);;All files (*)")
        if path:
            self._open_mat(Path(path))

    def _open_mat(self, path, subject=None, event_idx=0):
        try:
            loader = engine.WaveSegsLoader(path)
        except Exception as error:
            QMessageBox.critical(self, "Open failed", f"{path}\n\n{error}")
            return

        if self.loader is not None:
            self.loader.close()
        self.loader = loader
        self.mat_path = Path(path)
        self.csv_path = engine.csv_path_for(self.mat_path)
        self.classifications = engine.read_classifications(self.csv_path)

        self.text_inputs.setPlainText(engine.describe_inputs(loader))

        self.combo_subject.blockSignals(True)
        self.combo_subject.clear()
        self.combo_subject.addItems(loader.subjects)
        if subject and subject in loader.subjects:
            self.combo_subject.setCurrentText(subject)
        self.combo_subject.blockSignals(False)

        self._rebuild_index(event_idx=event_idx)

    def _on_selection_changed(self, _value):
        if self.loader is not None:
            self._rebuild_index(event_idx=0)

    def _rebuild_index(self, event_idx=0):
        subject = self.combo_subject.currentText()
        if not subject:
            return
        condition = self.combo_condition.currentText()
        self.entries, counts = self.loader.build_index(subject, condition)

        if not self.entries:
            self._set_controls_enabled(False)
            self.figure.clear()
            self.canvas.draw_idle()
            self.statusBar().showMessage(
                f"{subject} / {condition}: no events after exclusions.")
            return

        self.spin_go_to.blockSignals(True)
        self.spin_go_to.setMaximum(len(self.entries))
        self.spin_go_to.blockSignals(False)

        self.event_idx = max(0, min(int(event_idx), len(self.entries) - 1))
        self._set_controls_enabled(True)
        n_labeled = sum(1 for entry in self.entries
                        if engine.label_key(entry) in self.classifications)
        self.statusBar().showMessage(
            engine.describe_index(subject, counts, len(self.entries))
            + f" | {n_labeled} already labeled")
        self._show_current()

    # ── Navigation ────────────────────────────────────────────────────────────
    def _step(self, delta):
        if self.entries:
            self._go_to(self.event_idx + delta)

    def _go_to(self, index):
        if not self.entries:
            return
        index = max(0, min(int(index), len(self.entries) - 1))
        if index != self.event_idx:
            self.event_idx = index
            self._show_current()

    def _on_spin_changed(self, value):
        self._go_to(int(value) - 1)

    # ── Drawing ───────────────────────────────────────────────────────────────
    def _show_current(self):
        if not self.entries:
            return
        entry = self.entries[self.event_idx]
        mode = self.combo_mode.currentText()
        which_segment = "short" if mode == engine.MODE_FIGURE else "long"

        try:
            raw_segment = self.loader.get_segment(entry, which=which_segment)
        except Exception as error:
            self.statusBar().showMessage(f"Failed to read segment: {error}")
            return

        if raw_segment.size == 0 or not np.all(np.isfinite(raw_segment)):
            self.current_data = None
            self.figure.clear()
            self.canvas.draw_idle()
            self.statusBar().showMessage(
                f"Event {self.event_idx + 1}: empty or NaN segment - nothing to draw.")
            self._update_counter()
            return

        # Panel A2 shows the short segment beside the full second, so the long
        # modes read both. Figure mode already is the short segment.
        short_segment = None
        if which_segment == "long":
            try:
                short_segment = self.loader.get_segment(entry, which="short")
            except Exception:
                short_segment = None

        self.current_data = engine.compute_event(raw_segment, entry["fs_hz"], mode=mode,
                                                 short_segment=short_segment)
        existing = self.classifications.get(engine.label_key(entry))
        label = existing["label"] if existing else None

        engine.draw_event(self.figure, self.current_data, entry, mode, label=label)
        self.canvas.draw_idle()

        for name, button in self.label_buttons.items():
            button.setChecked(name == label)
        self._update_counter()

        message = (f"{entry['subject']} row {entry['row_idx'] + 1} "
                   f"ripple {entry['ripple_idx'] + 1} | {entry['condition']} | "
                   f"{entry['electrode']} ch{entry['channel']}")
        if entry["overlap_long"]:
            message += " | neighbor in long window"
        elif entry["overlap_short"]:
            message += " | neighbor in short window"
        message += f" | {label}" if label else " | unlabeled"
        self.statusBar().showMessage(message)
        self._save_state()

    def _update_counter(self):
        self.label_counter.setText(f"Event {self.event_idx + 1} / {len(self.entries)}")
        self.spin_go_to.blockSignals(True)
        self.spin_go_to.setValue(self.event_idx + 1)
        self.spin_go_to.blockSignals(False)

    # ── Labeling ──────────────────────────────────────────────────────────────
    def _apply_label(self, label):
        if self.current_data is None or not self.entries:
            return
        entry = self.entries[self.event_idx]
        mode = self.combo_mode.currentText()

        self.classifications[engine.label_key(entry)] = engine.classification_row(
            entry, self.current_data, label, self.mat_path, mode)
        engine.write_classifications(self.csv_path, self.classifications)

        engine.draw_event(self.figure, self.current_data, entry, mode, label=label)
        self.canvas.draw_idle()
        engine.save_event_figure(self.figure, entry, label, self.mat_path, mode,
                                 formats=engine.FORMATS_ON_LABEL)

        if label != engine.LABEL_FOR_LATER:
            for name, button in self.label_buttons.items():
                button.setChecked(name == label)

        advance = self.check_auto_advance.isChecked() or label == engine.LABEL_FOR_LATER
        if advance and self.event_idx < len(self.entries) - 1:
            self._go_to(self.event_idx + 1)
        else:
            self.statusBar().showMessage(
                f"Event {self.event_idx + 1}/{len(self.entries)} - labeled {label}")
            self._save_state()

    def _on_save_figure(self):
        if self.current_data is None or not self.entries:
            return
        entry = self.entries[self.event_idx]
        existing = self.classifications.get(engine.label_key(entry))
        label = existing["label"] if existing else "unlabeled"
        written = engine.save_event_figure(self.figure, entry, label, self.mat_path,
                                           self.combo_mode.currentText(),
                                           formats=engine.FORMATS_ON_DEMAND)
        self.statusBar().showMessage("Wrote " + ", ".join(str(path) for path in written))

    # ── Interface snapshot ────────────────────────────────────────────────────
    def _on_save_interface(self):
        if self.current_data is None or not self.entries:
            return
        entry = self.entries[self.event_idx]
        mode = self.combo_mode.currentText()
        directory = engine.output_dir_for(self.mat_path) / "interface"
        directory.mkdir(parents=True, exist_ok=True)
        stem = (f"{entry['subject']}_row{entry['row_idx'] + 1:03d}"
                f"_rip{entry['ripple_idx'] + 1:05d}_{engine.mode_tag(mode)}_interface")
        svg_path = directory / f"{stem}.svg"
        png_path = directory / f"{stem}.png"
        try:
            self.grab().save(str(png_path))
            svg_path.write_text(self.interface_svg(), encoding="utf-8")
        except Exception as error:
            QMessageBox.critical(self, "Save interface failed", str(error))
            return
        self.statusBar().showMessage(f"Wrote {svg_path} and {png_path.name}")

    def interface_svg(self):
        """
        The window as one SVG document, in window pixels.

        Qt paints its own widgets into the SVG as vector shapes and text. The
        canvas is the one widget Qt can only paint as a bitmap, so it is hidden
        for that pass (its place in the layout is kept) and matplotlib's SVG of
        the same figure, at the same size, is placed in the gap, clipped to the
        visible part of the scroll area.
        """
        policy = self.canvas.sizePolicy()
        policy.setRetainSizeWhenHidden(True)
        self.canvas.setSizePolicy(policy)

        window_buffer = QBuffer()
        window_buffer.open(QIODevice.OpenModeFlag.WriteOnly)
        generator = QSvgGenerator()
        generator.setOutputDevice(window_buffer)
        generator.setSize(QSize(self.width(), self.height()))
        generator.setViewBox(QRect(0, 0, self.width(), self.height()))
        generator.setTitle(self.windowTitle())
        self.canvas.hide()
        try:
            painter = QPainter(generator)
            self.render(painter, QPoint(0, 0))
            painter.end()
        finally:
            self.canvas.show()
        window_buffer.close()
        window_text = bytes(window_buffer.data()).decode("utf-8")
        # Qt writes the page size in millimetres and declares the SVG Tiny
        # profile. State the size in window pixels and plain SVG 1.1, because
        # the figure placed below uses clipping and styles that Tiny lacks.
        window_text = re.sub(r'<svg width="[^"]*" height="[^"]*"',
                             f'<svg width="{self.width()}" height="{self.height()}"',
                             window_text, count=1)
        window_text = window_text.replace('version="1.2" baseProfile="tiny"',
                                          'version="1.1"', 1)

        # The figure, drawn by matplotlib as vectors with text kept as text.
        buffer = io.StringIO()
        with matplotlib.rc_context({"svg.fonttype": "none",
                                    "font.sans-serif": SNAPSHOT_SANS_FONTS,
                                    "font.monospace": SNAPSHOT_MONO_FONTS}):
            self.figure.savefig(buffer, format="svg", facecolor="white")
        self.canvas.draw_idle()
        figure_text = buffer.getvalue()
        view_box = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', figure_text)
        figure_width_pt, figure_height_pt = float(view_box.group(1)), float(view_box.group(2))
        body_start = figure_text.index(">", figure_text.index("<svg")) + 1
        figure_body = figure_text[body_start:figure_text.rindex("</svg>")]
        # matplotlib's style rule is written for a whole document; limit it to
        # the figure so it cannot restyle the Qt widgets around it.
        figure_body = figure_body.replace("*{stroke-linejoin", "#swr_figure *{stroke-linejoin")
        # Keep runs of spaces (the title line, the aligned metrics table).
        figure_body = figure_body.replace(
            '<text style="', '<text xml:space="preserve" style="white-space: pre; ')

        canvas_origin = self.canvas.mapTo(self, QPoint(0, 0))
        viewport = self.scroll_area.viewport()
        viewport_origin = viewport.mapTo(self, QPoint(0, 0))
        scale_x = self.canvas.width() / figure_width_pt
        scale_y = self.canvas.height() / figure_height_pt
        figure_group = (
            f'<defs><clipPath id="swr_figure_clip"><rect x="{viewport_origin.x()}" '
            f'y="{viewport_origin.y()}" width="{viewport.width()}" '
            f'height="{viewport.height()}"/></clipPath></defs>\n'
            f'<g clip-path="url(#swr_figure_clip)">\n'
            f'<g id="swr_figure" transform="translate({canvas_origin.x()},{canvas_origin.y()}) '
            f'scale({scale_x:.6f},{scale_y:.6f})">\n{figure_body}\n</g>\n</g>\n')
        closing = window_text.rindex("</svg>")
        return window_text[:closing] + figure_group + window_text[closing:]


def main():
    parser = argparse.ArgumentParser(description="RippleScope curation interface")
    parser.add_argument("--mat", type=str, default=None,
                        help="path to an all_subs_wave_data .mat")
    parser.add_argument("--subject", type=str, default=None,
                        help="subject group to open, e.g. SimA")
    arguments, _ = parser.parse_known_args()

    application = QApplication(sys.argv)
    if sys.platform == "darwin":
        # The native macOS style cannot paint buttons into the interface SVG.
        application.setStyle("Fusion")
    # Light colors in dark mode too: the label buttons and the figure are light.
    application.styleHints().setColorScheme(Qt.ColorScheme.Light)
    window = RippleScopeWindow(mat_path=arguments.mat, subject=arguments.subject)
    window.show()
    sys.exit(application.exec())


if __name__ == "__main__":
    main()
