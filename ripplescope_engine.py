"""
ripplescope_engine.py
=====================
Signal processing, drawing and label files for the RippleScope curation
interface. The window itself is in ripplescope_gui.py.

Three views, three backgrounds
------------------------------
The views measure the ripple against different backgrounds:
    MODE_QC       peak vs this segment's own per-frequency median (+/-500 ms).
                  "Above what this channel was doing around the event."
    MODE_PSD_1F   peak vs a fitted 1/f line, ripple band excluded from the fit.
                  "Above the aperiodic component."
    MODE_FIGURE   short (+/-100 ms) window, no background removal in the PSD.
Units differ accordingly (log10 over median vs dB over fit) and are written to
the label table in peak_units, so every row says what its numbers mean.

Design notes
------------
a. Overlap flags and the nearest inter-ripple interval are computed here from
   iri_prev and iri_next:
       iri_nearest    = nanmin(|iri_prev|, |iri_next|)
       overlap_short  = iri_nearest <= win_short_sec
       overlap_long   = iri_nearest <= win_long_sec
   The rule is printed by describe_inputs() so it is never invisible.
b. Labels are keyed by (subject, row_idx, ripple_idx), not by position in the
   event list, so the label table survives a change to the list-building rule.
c. No PASS / REVIEW verdict. The peak metrics are printed as numbers only.
d. The sampling rate is read per subject; the filters are rebuilt for it.
e. The .mat file is read with scipy.io.loadmat, which opens MATLAB files up to
   version 7. Files saved with -v7.3 must be saved again with -v7.
f. The top-level keys of the file may carry a session suffix. The "subject"
   field inside each row is the name shown in the window and in the label table.
g. Panel A (raw trace) is detrended and not tapered. That is display only: the
   other panels and every metric use the tapered signal.

Tested with Python 3.12, numpy 2.4.4, scipy 1.17.1, matplotlib 3.10.9,
PySide6 6.11.0.
"""

import csv
from datetime import datetime
from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.ndimage import gaussian_filter
from scipy.signal import (butter, decimate, detrend, filtfilt, find_peaks,
                          hilbert, peak_prominences, welch)

import matplotlib.gridspec as gridspec
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator

# ═══════════════════════════════════════════════════════════════════════════════
# SETTINGS -- everything editable lives in this block
# ═══════════════════════════════════════════════════════════════════════════════

# ── Paths ─────────────────────────────────────────────────────────────────────
SCRIPT_DIR = Path(__file__).resolve().parent
INPUT_MAT_PATH = SCRIPT_DIR / "examples" / "simulated_recording.mat"   # opened at start
OUTPUT_ROOT = SCRIPT_DIR / "output"

# ── File schema ───────────────────────────────────────────────────────────────
TOP_LEVEL_GROUP = "all_subs_wave_data"
WAVE_DATA_GROUP = "wave_data"

# ── Condition handling (SegAG is never shown) ─────────────────────────────────
EXCLUDED_CONDITIONS = ("SegAG",)
SELECTABLE_CONDITIONS = ("all", "SegEG", "SegBL")

# ── Ripple band and filters ───────────────────────────────────────────────────
RIPPLE_LOW_HZ = 70
RIPPLE_HIGH_HZ = 180
BANDPASS_ORDER = 4
KAISER_BETA = 5
HIGHPASS_CUTOFF_HZ = 2

# Hilbert power is low-passed so the trace mirrors the SMOOTHED detection power
# used by St08 (LPcutoff = round(mean(ripple band) / pi)), not the raw spiky
# envelope. Kept from v11.
POWER_LOWPASS_HZ = round((RIPPLE_LOW_HZ + RIPPLE_HIGH_HZ) / 2 / np.pi)  # ~= 40 Hz

# ── Panel A display conditioning (amended 2026-08-16) ─────────────────────────
# Panel A used to be raw * kaiser(beta=5) with no other treatment, which put a
# ~20 uV ripple inside a ~140 uV axis and tapered both ends of the second to
# zero. Two changes, DISPLAY ONLY:
#   PANEL_A_DETREND       "linear" removes mean and slow ramp; "constant" is a
#                         plain demean; "none" restores the old behaviour.
#                         Detrending is not frequency-selective, so it cannot
#                         create or hide an oscillation.
#   PANEL_A_APPLY_KAISER  False draws the untapered trace. The Kaiser window is
#                         a spectral-analysis device; at +/-500 ms its weight is
#                         0.037, so the old decay at both ends was the window.
# Panels B, C, D and every metric still run on the windowed signal, so no
# measured number changes with these two settings.
PANEL_A_DETREND = "linear"
PANEL_A_APPLY_KAISER = False

# ── Spectrogram (shared by both modes) ────────────────────────────────────────
SPECTROGRAM_FREQS_HZ = np.arange(1, 201)
SPECTROGRAM_NUM_CYCLES = 5
SPECTROGRAM_DOWNSAMPLE = 4
SPECTROGRAM_GAUSS_SIGMA = 2.5

# ── QC-mode spectrum ──────────────────────────────────────────────────────────
# The spectrogram is median-normalized over the whole long segment (= baseline);
# the spectrum is then read from only +/- this window around t = 0 (= signal).
SPECTRUM_READ_WINDOW_SEC = 0.040
SPECTRUM_VIEW_MARGIN_HZ = 15
SPECTRUM_SMOOTH_BINS = 1
BACKGROUND_FREQ_MIN_HZ = 50
BACKGROUND_FREQ_MAX_HZ = 200

# ── PSD + 1/f mode (panels E and F) ─────────────────────────────────────────
# The 1/f fit is done on
# log10(frequency) with the ripple band EXCLUDED, so the bump cannot pull the
# baseline up and make itself look smaller.
LONG_PSD_NPERSEG = 512
LONG_PSD_NOVERLAP = 384
LONG_PSD_NFFT = 1024
LONG_PSD_WINDOW = "hamming"
LONG_PSD_HIGHPASS_HZ = 2
LONG_PSD_LOWPASS_HZ = 200
LONG_PSD_FREQ_MIN_HZ = 2
LONG_PSD_FREQ_MAX_HZ = 200
ONEOVERF_EXCLUDE_BAND = (RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ)
ONEOVERF_FIT_MIN_HZ = 5
ONEOVERF_FIT_MAX_HZ = 200

# ── Figure-mode Welch PSD (ported from v4, with its overlap defect repaired) ──
FIGURE_PSD_NPERSEG = 128
FIGURE_PSD_NOVERLAP = 96      # v4 asked for 192 -> clamped to 127 (99.2%). 96 = 75%.
FIGURE_PSD_NFFT = 512
FIGURE_PSD_WINDOW = "hamming"
FIGURE_PSD_HIGHPASS_HZ = 4
FIGURE_PSD_LOWPASS_HZ = 200
FIGURE_PSD_FREQ_MIN_HZ = 2
FIGURE_PSD_FREQ_MAX_HZ = 190
FIGURE_PSD_YMIN_DB = -50
FIGURE_PSD_YMAX_DB = -10
FIGURE_MODE_TIME_LIMIT_SEC = 0.125

# ── Long-window display markers (kept from v11) ───────────────────────────────
NEIGHBOR_RECT_HALF_SEC = 0.035
TARGET_WINDOW_ALPHA = 0.10
NEIGHBOR_WINDOW_ALPHA = 0.26

# ── Labels ────────────────────────────────────────────────────────────────────
LABELS = ["SWR", "Ripple ONLY", "Doubt", "NOT SWR"]
LABEL_FOR_LATER = "For Later"
LABEL_COLORS = {
    "SWR":         "#A6E8A6",
    "Ripple ONLY": "#C9B3F0",
    "Doubt":       "#FFF3A3",
    "NOT SWR":     "#F4B0A6",
    "For Later":   "#BEE3F8",
}

# ── Modes and saving ──────────────────────────────────────────────────────────
MODE_QC = "QC (long window, 6 panels)"
MODE_FIGURE = "Figure (short window, 5 panels)"
MODE_PSD_1F = "PSD + 1/f (long window, 6 panels)"
MODES = (MODE_QC, MODE_FIGURE, MODE_PSD_1F)

# The two QC-style modes measure the peak against different backgrounds and in
# different units. The unit is written to the CSV so a row is never ambiguous.
PEAK_UNITS = {
    MODE_QC: "log10_over_segment_median",
    MODE_FIGURE: "log10_over_segment_median",
    MODE_PSD_1F: "dB_over_1f_fit",
}

# Labeling saves one PNG per event (fast enough at 122k events). The explicit
# "Save figure" action writes all three formats for the current event only.
FORMATS_ON_LABEL = ("png",)
FORMATS_ON_DEMAND = ("png", "svg", "pdf")
PNG_DPI = 300                 # v4's 300, not v11's 220

CSV_FIELDS = [
    "subject", "row_idx", "ripple_idx",            # the composite key
    "condition", "set_code", "electrode", "channel",
    "label", "timestamp", "mat_file", "mode",
    "fs_hz", "pos_sec", "peak_smp",
    "iri_prev_ms", "iri_next_ms", "iri_nearest_ms",
    "overlap_short", "overlap_long", "edge_short",
    "peak_freq_hz", "peak_height", "peak_units", "peak_prominence",
    "peak_margin", "peak_noise_z", "peak_edge_distance_hz",
    "oneoverf_slope_db_per_decade",
    "power_peak_time_ms", "power_peak_z", "spectrum_read_window_ms",
]

# ═══════════════════════════════════════════════════════════════════════════════
# Filters
# ═══════════════════════════════════════════════════════════════════════════════


def make_bandpass(low_hz, high_hz, sampling_rate_hz, order=BANDPASS_ORDER):
    nyquist_hz = sampling_rate_hz / 2.0
    return butter(order, [low_hz / nyquist_hz, high_hz / nyquist_hz], btype="bandpass")


def make_highpass(cutoff_hz, sampling_rate_hz, order=2):
    nyquist_hz = sampling_rate_hz / 2.0
    return butter(order, cutoff_hz / nyquist_hz, btype="high")


def make_lowpass(cutoff_hz, sampling_rate_hz, order=2):
    nyquist_hz = sampling_rate_hz / 2.0
    return butter(order, cutoff_hz / nyquist_hz, btype="low")


# ═══════════════════════════════════════════════════════════════════════════════
# Loader for the all_subs_wave_data layout (scipy.io.loadmat, note e above)
#
#   all_subs_wave_data.<RawSubjectKey>.Fs, win_short_sec, win_long_sec
#                                      .wave_data = [ {Channel_no, ElNames,
#                                          Pos_sec, SET, condition, subject,
#                                          edge_flag_long, edge_flag_short,
#                                          iri_next, iri_prev, peak_smp,
#                                          raw_seg_long, raw_seg_short}, ... ]
#
# wave_data is a list of structs, one per electrode x condition x SET combo
# (a "row" in the sense the rest of this file uses); each struct's fields are
# vectors over that combo's ripples. RawSubjectKey may carry a session suffix
# (SubNN_01); the struct's own "subject" field does not, and that bare name is
# what this loader exposes everywhere (note f).
#
# scipy.io.loadmat has no lazy read: opening the file loads all subjects'
# waveform segments into memory at once.
# ═══════════════════════════════════════════════════════════════════════════════


class WaveSegsLoader:

    def __init__(self, mat_path):
        self.mat_path = Path(mat_path)
        mat_data = sio.loadmat(str(self.mat_path), simplify_cells=True)

        if TOP_LEVEL_GROUP not in mat_data:
            top_level_keys = [key for key in mat_data.keys() if not key.startswith("__")]
            raise ValueError(
                f"No '{TOP_LEVEL_GROUP}' variable in {self.mat_path}.\n"
                f"Top-level variables present: {top_level_keys}\n"
                f"The layout RippleScope reads is described in README.md."
            )
        raw_root = mat_data[TOP_LEVEL_GROUP]

        self.subjects = []
        self.subject_meta = {}
        self._subject_rows = {}
        for raw_key, subject_data in raw_root.items():
            wave_data_rows = subject_data[WAVE_DATA_GROUP]
            # A subject with exactly one electrode/condition/SET combo loses
            # its struct-array wrapper under simplify_cells=True: wave_data
            # is then a single dict, not a length-1 list of dicts.
            if isinstance(wave_data_rows, dict):
                wave_data_rows = [wave_data_rows]
            subject = wave_data_rows[0]["subject"] if wave_data_rows else raw_key
            self._subject_rows[subject] = wave_data_rows
            self.subjects.append(subject)
            self.subject_meta[subject] = {
                "fs_hz": float(subject_data["Fs"]),
                "win_short_sec": float(subject_data["win_short_sec"]),
                "win_long_sec": float(subject_data["win_long_sec"]),
                "n_rows": len(wave_data_rows),
            }

        self._index_cache = {}

    # ── Low-level helpers over the loaded struct rows ─────────────────────────
    @staticmethod
    def _read_vector(row, field_name):
        return np.atleast_1d(np.asarray(row[field_name], dtype=float))

    @staticmethod
    def _vector_value(vector, idx):
        if idx >= len(vector) or not np.isfinite(vector[idx]):
            return None
        return float(vector[idx])

    # ── Index ─────────────────────────────────────────────────────────────────
    def build_index(self, subject, condition_filter="all"):
        """
        Flat list of usable events for one subject.

        Exclusions, in order:
          1. condition in EXCLUDED_CONDITIONS  -> never indexed (SegAG rule)
          2. condition not matching the filter -> not indexed this pass
          3. edge_flag_long                    -> dropped; the long window is what
                                                  both modes' spectrogram needs
        edge_flag_short is carried on the entry rather than used to exclude, so a
        figure-mode event that is short-edge-flagged is visible and marked.
        """
        cache_key = (subject, condition_filter)
        if cache_key in self._index_cache:
            return self._index_cache[cache_key]

        meta = self.subject_meta[subject]
        wave_data_rows = self._subject_rows[subject]

        entries = []
        counts = {"rows_seen": 0, "rows_excluded_condition": 0, "rows_filtered_out": 0,
                  "ripples_seen": 0, "ripples_dropped_edge_long": 0,
                  "ripples_flagged_edge_short": 0, "ripples_overlap_long": 0,
                  "ripples_overlap_short": 0}

        for row_idx in range(meta["n_rows"]):
            counts["rows_seen"] += 1
            row = wave_data_rows[row_idx]
            condition = row["condition"]

            if condition in EXCLUDED_CONDITIONS:
                counts["rows_excluded_condition"] += 1
                continue
            if condition_filter != "all" and condition != condition_filter:
                counts["rows_filtered_out"] += 1
                continue

            electrode = row["ElNames"]
            channel = int(row["Channel_no"])
            set_code = int(row["SET"])

            edge_long = self._read_vector(row, "edge_flag_long").astype(bool)
            edge_short = self._read_vector(row, "edge_flag_short").astype(bool)
            iri_prev = self._read_vector(row, "iri_prev")
            iri_next = self._read_vector(row, "iri_next")
            pos_sec = self._read_vector(row, "Pos_sec")
            peak_smp = self._read_vector(row, "peak_smp")

            for ripple_idx in range(len(edge_long)):
                counts["ripples_seen"] += 1
                if edge_long[ripple_idx]:
                    counts["ripples_dropped_edge_long"] += 1
                    continue

                iri_prev_value = self._vector_value(iri_prev, ripple_idx)
                iri_next_value = self._vector_value(iri_next, ripple_idx)
                neighbor_distances = [abs(value) for value in (iri_prev_value, iri_next_value)
                                      if value is not None]
                iri_nearest_value = min(neighbor_distances) if neighbor_distances else None

                # Note a: overlap flags are absent from this file and are
                # recomputed from the inter-ripple intervals.
                overlap_short = (iri_nearest_value is not None
                                 and iri_nearest_value <= meta["win_short_sec"])
                overlap_long = (iri_nearest_value is not None
                                and iri_nearest_value <= meta["win_long_sec"])

                is_edge_short = bool(edge_short[ripple_idx]) if ripple_idx < len(edge_short) else False
                counts["ripples_flagged_edge_short"] += int(is_edge_short)
                counts["ripples_overlap_short"] += int(overlap_short)
                counts["ripples_overlap_long"] += int(overlap_long)

                entries.append({
                    "subject": subject,
                    "row_idx": row_idx,
                    "ripple_idx": ripple_idx,
                    "condition": condition,
                    "set_code": set_code,
                    "electrode": electrode,
                    "channel": channel,
                    "fs_hz": meta["fs_hz"],
                    "win_short_sec": meta["win_short_sec"],
                    "win_long_sec": meta["win_long_sec"],
                    "pos_sec": self._vector_value(pos_sec, ripple_idx),
                    "peak_smp": self._vector_value(peak_smp, ripple_idx),
                    "iri_prev": iri_prev_value,
                    "iri_next": iri_next_value,
                    "iri_nearest": iri_nearest_value,
                    "overlap_short": overlap_short,
                    "overlap_long": overlap_long,
                    "edge_short": is_edge_short,
                })

        self._index_cache[cache_key] = (entries, counts)
        return entries, counts

    # ── Segments ──────────────────────────────────────────────────────────────
    def get_segment(self, entry, which="long"):
        row = self._subject_rows[entry["subject"]][entry["row_idx"]]
        field_name = "raw_seg_long" if which == "long" else "raw_seg_short"
        cell_array = row[field_name]
        # A row with exactly one ripple loses its cell wrapper under
        # simplify_cells=True: cell_array is then the waveform itself, not a
        # length-1 object array of waveforms.
        if isinstance(cell_array, np.ndarray) and cell_array.dtype == object:
            waveform = cell_array[entry["ripple_idx"]]
        else:
            waveform = cell_array
        return np.asarray(waveform).flatten().astype(float)

    def close(self):
        self._subject_rows = None


# ═══════════════════════════════════════════════════════════════════════════════
# Input declaration
# ═══════════════════════════════════════════════════════════════════════════════


def describe_inputs(loader):
    """Return the text block both front ends print before anything is drawn."""
    lines = []
    stat = loader.mat_path.stat()
    lines.append("INPUT")
    lines.append(f"  file      : {loader.mat_path.name}")
    lines.append(f"  size      : {stat.st_size / 1e9:.3f} GB")
    lines.append(f"  modified  : {datetime.fromtimestamp(stat.st_mtime):%Y-%m-%d %H:%M}")
    lines.append(f"  group     : /{TOP_LEVEL_GROUP}")
    lines.append(f"  subjects  : {len(loader.subjects)}  ({', '.join(loader.subjects)})")

    total_rows = sum(meta["n_rows"] for meta in loader.subject_meta.values())
    sampling_rates = sorted({meta["fs_hz"] for meta in loader.subject_meta.values()})
    lines.append(f"  rows      : {total_rows}")
    lines.append(f"  Fs present: {', '.join(f'{rate:.0f} Hz' for rate in sampling_rates)}"
                 f"   (filters are rebuilt per subject)")

    lines.append("")
    lines.append("RECOMPUTED FIELDS (absent from this file; see engine docstring, note a)")
    lines.append("  iri_nearest   = nanmin(|iri_prev|, |iri_next|)")
    lines.append("  overlap_short = iri_nearest <= win_short_sec")
    lines.append("  overlap_long  = iri_nearest <= win_long_sec")

    lines.append("")
    lines.append("EFFECTIVE SETTINGS (printed, not assumed)")
    lowest_rate = min(sampling_rates)
    downsampled_rate = lowest_rate / SPECTROGRAM_DOWNSAMPLE
    lines.append(f"  spectrogram   : ds={SPECTROGRAM_DOWNSAMPLE} (scipy.decimate, anti-aliased), "
                 f"fs_ds={downsampled_rate:.0f} Hz, Nyquist={downsampled_rate / 2:.0f} Hz, "
                 f"top frequency requested={SPECTROGRAM_FREQS_HZ[-1]} Hz "
                 f"-> {'OK' if SPECTROGRAM_FREQS_HZ[-1] < downsampled_rate / 2 else 'ABOVE NYQUIST'}")
    figure_overlap_pct = 100.0 * min(FIGURE_PSD_NOVERLAP, FIGURE_PSD_NPERSEG - 1) / FIGURE_PSD_NPERSEG
    lines.append(f"  figure PSD    : nperseg={FIGURE_PSD_NPERSEG}, "
                 f"noverlap={FIGURE_PSD_NOVERLAP} -> {figure_overlap_pct:.1f}% overlap, "
                 f"nfft={FIGURE_PSD_NFFT}")
    long_overlap_pct = 100.0 * min(LONG_PSD_NOVERLAP, LONG_PSD_NPERSEG - 1) / LONG_PSD_NPERSEG
    lines.append(f"  PSD+1/f mode  : nperseg={LONG_PSD_NPERSEG}, "
                 f"noverlap={LONG_PSD_NOVERLAP} -> {long_overlap_pct:.1f}% overlap, "
                 f"nfft={LONG_PSD_NFFT}; fit {ONEOVERF_FIT_MIN_HZ}-{ONEOVERF_FIT_MAX_HZ} Hz "
                 f"excluding {RIPPLE_LOW_HZ}-{RIPPLE_HIGH_HZ} Hz")
    lines.append(f"  panel A       : {PANEL_A_DETREND} detrend, "
                 f"Kaiser {'on' if PANEL_A_APPLY_KAISER else 'off'} (display only; "
                 f"B, C, D and all metrics still use the windowed signal)")
    lines.append(f"  power lowpass : {POWER_LOWPASS_HZ} Hz (matches St08 smoothing)")
    lines.append(f"  spectrum read : +/-{SPECTRUM_READ_WINDOW_SEC * 1000:.0f} ms around t=0")
    lines.append(f"  excluded      : {', '.join(EXCLUDED_CONDITIONS)} (never shown)")
    return "\n".join(lines)


def describe_index(subject, counts, n_entries):
    return (f"{subject}: {n_entries} events indexed | "
            f"{counts['rows_seen']} rows "
            f"({counts['rows_excluded_condition']} excluded by condition, "
            f"{counts['rows_filtered_out']} filtered out) | "
            f"{counts['ripples_seen']} ripples, "
            f"{counts['ripples_dropped_edge_long']} dropped (long edge) | "
            f"{counts['ripples_flagged_edge_short']} short-edge flagged, "
            f"{counts['ripples_overlap_short']} short-overlap, "
            f"{counts['ripples_overlap_long']} long-overlap")


# ═══════════════════════════════════════════════════════════════════════════════
# Signal pipeline
# ═══════════════════════════════════════════════════════════════════════════════


def morlet_wavelet(frequency_hz, sampling_rate_hz, num_cycles):
    sigma = num_cycles / (2.0 * np.pi * frequency_hz)
    wavelet_time = np.arange(-3 * sigma, 3 * sigma, 1.0 / sampling_rate_hz)
    wavelet = (np.exp(2j * np.pi * frequency_hz * wavelet_time)
               * np.exp(-wavelet_time ** 2 / (2 * sigma ** 2)))
    return wavelet / np.sqrt(np.sum(np.abs(wavelet) ** 2))


def compute_spectrogram(signal, sampling_rate_hz):
    """Morlet spectrogram, median-normalized per frequency, on a decimated signal."""
    downsampled_rate_hz = sampling_rate_hz / SPECTROGRAM_DOWNSAMPLE
    downsampled = decimate(signal, SPECTROGRAM_DOWNSAMPLE, ftype="iir", zero_phase=True)
    windowed = downsampled * np.kaiser(len(downsampled), KAISER_BETA)

    n_samples = len(windowed)
    spectrogram = np.zeros((len(SPECTROGRAM_FREQS_HZ), n_samples))
    for frequency_i, frequency_hz in enumerate(SPECTROGRAM_FREQS_HZ):
        wavelet = morlet_wavelet(frequency_hz, downsampled_rate_hz, SPECTROGRAM_NUM_CYCLES)
        convolved = np.convolve(windowed, wavelet, mode="full")
        start = (len(convolved) - n_samples) // 2
        spectrogram[frequency_i] = np.abs(convolved[start:start + n_samples]) ** 2

    median_per_frequency = np.median(spectrogram, axis=1, keepdims=True)
    spectrogram_log = np.log10(spectrogram / (median_per_frequency + 1e-12) + 1e-12)
    spectrogram_smooth = gaussian_filter(spectrogram_log, sigma=SPECTROGRAM_GAUSS_SIGMA)
    time_downsampled = (np.arange(n_samples) - n_samples // 2) / downsampled_rate_hz
    return spectrogram_smooth, time_downsampled, downsampled_rate_hz


def smooth_1d(values, n_bins=3):
    values = np.asarray(values, dtype=float)
    n_bins = int(max(1, n_bins))
    if n_bins == 1 or values.size < n_bins:
        return values.copy()
    if n_bins % 2 == 0:
        n_bins += 1
    padded = np.pad(values, pad_width=n_bins // 2, mode="edge")
    return np.convolve(padded, np.ones(n_bins) / n_bins, mode="valid")


def robust_mad(values):
    """Median absolute deviation, scaled to behave like a standard deviation."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return float("nan")
    median = np.median(values)
    return float(1.4826 * np.median(np.abs(values - median)) + 1e-12)


def short_window_spectrum(spectrogram, time_downsampled):
    """
    Collapse the long-median-normalized spectrogram to one spectrum, averaging
    only |t| <= SPECTRUM_READ_WINDOW_SEC. The long window set the baseline; this
    short window reads the ripple.
    """
    if spectrogram.size == 0 or time_downsampled.size == 0:
        return SPECTROGRAM_FREQS_HZ.astype(float), np.full(len(SPECTROGRAM_FREQS_HZ), np.nan)
    in_window = np.abs(time_downsampled) <= SPECTRUM_READ_WINDOW_SEC
    if not in_window.any():
        in_window = np.zeros_like(time_downsampled, dtype=bool)
        in_window[int(np.argmin(np.abs(time_downsampled)))] = True
    return (SPECTROGRAM_FREQS_HZ.astype(float),
            np.nanmean(spectrogram[:, in_window], axis=1))


def measure_band_peak(frequencies, spectrum):
    """
    Ripple-band peak of the background-corrected spectrum, with its metrics.

    Note c: metrics only. No PASS / REVIEW verdict is produced here or
    anywhere downstream. Units are log10 relative to the per-frequency median.
    """
    frequencies = np.asarray(frequencies, dtype=float)
    smoothed = smooth_1d(np.asarray(spectrum, dtype=float), SPECTRUM_SMOOTH_BINS)
    in_band = (frequencies >= RIPPLE_LOW_HZ) & (frequencies <= RIPPLE_HIGH_HZ)
    not_a_number = float("nan")

    empty_result = dict(spectrum=smoothed, peak_freq_hz=not_a_number,
                        peak_height=not_a_number, peak_prominence=not_a_number,
                        peak_margin=not_a_number, peak_noise_z=not_a_number,
                        peak_edge_distance_hz=not_a_number)
    if not in_band.any() or not np.isfinite(smoothed).any():
        return empty_result

    band_indices = np.where(in_band)[0]
    band_values = smoothed[band_indices]
    local_peaks, _ = find_peaks(band_values)
    if local_peaks.size:
        chosen_index = int(band_indices[local_peaks[np.argmax(band_values[local_peaks])]])
    else:
        chosen_index = int(band_indices[np.argmax(band_values)])

    try:
        prominence = float(peak_prominences(smoothed, [chosen_index])[0][0])
    except Exception:
        prominence = not_a_number

    background_mask = ((frequencies >= BACKGROUND_FREQ_MIN_HZ)
                       & (frequencies <= BACKGROUND_FREQ_MAX_HZ) & ~in_band)
    background = smoothed[background_mask] if background_mask.any() else smoothed[~in_band]
    background_median = float(np.median(background)) if background.size else 0.0
    background_noise = robust_mad(background) if background.size else not_a_number
    background_max = float(np.max(background)) if background.size else not_a_number

    peak_frequency_hz = float(frequencies[chosen_index])
    peak_height = float(smoothed[chosen_index])
    return dict(
        spectrum=smoothed,
        peak_freq_hz=peak_frequency_hz,
        peak_height=peak_height,
        peak_prominence=prominence,
        peak_margin=(float(peak_height - background_max)
                     if np.isfinite(background_max) else not_a_number),
        peak_noise_z=(float((peak_height - background_median) / background_noise)
                      if np.isfinite(background_noise) else not_a_number),
        peak_edge_distance_hz=float(min(abs(peak_frequency_hz - RIPPLE_LOW_HZ),
                                        abs(RIPPLE_HIGH_HZ - peak_frequency_hz))),
    )


def compute_long_psd(raw_segment, sampling_rate_hz):
    """Welch PSD of the long segment, band-limited and z-scored. Restored from v10."""
    lowpass_b, lowpass_a = make_lowpass(LONG_PSD_LOWPASS_HZ, sampling_rate_hz, order=2)
    highpass_b, highpass_a = make_highpass(LONG_PSD_HIGHPASS_HZ, sampling_rate_hz, order=2)
    signal = filtfilt(lowpass_b, lowpass_a, raw_segment.astype(float))
    signal = filtfilt(highpass_b, highpass_a, signal)
    signal = (signal - signal.mean()) / (signal.std() + 1e-12)

    nperseg = int(min(LONG_PSD_NPERSEG, len(signal)))
    noverlap = int(min(LONG_PSD_NOVERLAP, nperseg - 1))
    nfft = int(max(LONG_PSD_NFFT, nperseg))
    frequencies, power = welch(signal, fs=sampling_rate_hz, window=LONG_PSD_WINDOW,
                               nperseg=nperseg, noverlap=noverlap, nfft=nfft,
                               scaling="density")
    return frequencies, 10.0 * np.log10(power + 1e-12)


def fit_one_over_f(frequencies, psd_db):
    """
    Fit psd_db ~ slope * log10(f) + intercept over ONEOVERF_FIT_MIN_HZ ..
    ONEOVERF_FIT_MAX_HZ, EXCLUDING the ripple band. The exclusion is the whole
    point: including the bump pulls the fit up and understates how far the ripple
    stands above its own background. Restored from v10.
    """
    frequencies = np.asarray(frequencies, dtype=float)
    psd_db = np.asarray(psd_db, dtype=float)
    in_fit = ((frequencies >= ONEOVERF_FIT_MIN_HZ) & (frequencies <= ONEOVERF_FIT_MAX_HZ)
              & ~((frequencies >= ONEOVERF_EXCLUDE_BAND[0])
                  & (frequencies <= ONEOVERF_EXCLUDE_BAND[1])))
    if in_fit.sum() < 3:
        return np.zeros_like(frequencies), float("nan"), float(np.median(psd_db))
    slope, intercept = np.polyfit(np.log10(frequencies[in_fit]), psd_db[in_fit], deg=1)
    fit_curve_db = slope * np.log10(np.maximum(frequencies, 0.1)) + intercept
    return fit_curve_db, float(slope), float(intercept)


def compute_figure_psd(raw_segment, sampling_rate_hz):
    """v4's PSD panel: band-limited, z-scored, Welch. No 1/f fit by design."""
    lowpass_b, lowpass_a = make_lowpass(FIGURE_PSD_LOWPASS_HZ, sampling_rate_hz, order=2)
    highpass_b, highpass_a = make_highpass(FIGURE_PSD_HIGHPASS_HZ, sampling_rate_hz, order=2)
    signal = filtfilt(lowpass_b, lowpass_a, raw_segment.astype(float))
    signal = filtfilt(highpass_b, highpass_a, signal)
    signal = (signal - signal.mean()) / (signal.std() + 1e-12)

    nperseg = int(min(FIGURE_PSD_NPERSEG, len(signal)))
    noverlap = int(min(FIGURE_PSD_NOVERLAP, nperseg - 1))
    nfft = int(max(FIGURE_PSD_NFFT, nperseg))
    frequencies, power = welch(signal, fs=sampling_rate_hz, window=FIGURE_PSD_WINDOW,
                               nperseg=nperseg, noverlap=noverlap, nfft=nfft,
                               scaling="density")
    return frequencies, 10.0 * np.log10(power + 1e-12)


def condition_for_display(segment):
    """
    Panel A only: detrend, and optionally skip the Kaiser window. Never a
    frequency-selective filter, so what is drawn is still the recorded signal.
    """
    segment = np.asarray(segment, dtype=float).flatten()
    if PANEL_A_DETREND in ("linear", "constant"):
        segment = detrend(segment, type=PANEL_A_DETREND)
    if PANEL_A_APPLY_KAISER:
        segment = segment * np.kaiser(len(segment), KAISER_BETA)
    return segment


def compute_event(raw_segment, sampling_rate_hz, mode=MODE_QC, short_segment=None):
    """
    Full pipeline for one event. Returns everything the drawing needs.

    short_segment is optional and used only by panel A2, the zoomed companion
    trace. It is the file's own raw_seg_short, conditioned the same way as A1,
    not a slice of the long segment.
    """
    raw_segment = np.asarray(raw_segment, dtype=float).flatten()
    n_samples = len(raw_segment)
    time_sec = (np.arange(n_samples) - n_samples // 2) / sampling_rate_hz

    bandpass_b, bandpass_a = make_bandpass(RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ, sampling_rate_hz)
    highpass_b, highpass_a = make_highpass(HIGHPASS_CUTOFF_HZ, sampling_rate_hz, 2)
    power_b, power_a = make_lowpass(POWER_LOWPASS_HZ, sampling_rate_hz, order=2)

    raw_kaiser = raw_segment * np.kaiser(n_samples, KAISER_BETA)
    ripple_band = filtfilt(bandpass_b, bandpass_a, raw_kaiser)

    hilbert_power = np.abs(hilbert(ripple_band)) ** 2
    hilbert_power = filtfilt(power_b, power_a, hilbert_power)
    z_power = (hilbert_power - hilbert_power.mean()) / (hilbert_power.std() + 1e-12)
    power_peak_i = int(np.argmax(z_power)) if z_power.size else 0

    highpassed = filtfilt(highpass_b, highpass_a, raw_segment)
    highpassed = (highpassed - highpassed.mean()) / (highpassed.std() + 1e-12)
    spectrogram, time_downsampled, downsampled_rate_hz = compute_spectrogram(
        highpassed, sampling_rate_hz)

    spectrum_frequencies, spectrum_values = short_window_spectrum(spectrogram, time_downsampled)
    peak = measure_band_peak(spectrum_frequencies, spectrum_values)

    display_trace = condition_for_display(raw_segment)
    if short_segment is None:
        display_trace_short = None
        time_sec_short = None
    else:
        display_trace_short = condition_for_display(short_segment)
        n_short = len(display_trace_short)
        time_sec_short = (np.arange(n_short) - n_short // 2) / sampling_rate_hz

    result = dict(
        time_sec=time_sec, raw_kaiser=raw_kaiser, ripple_band=ripple_band,
        z_power=z_power,
        display_trace=display_trace,
        display_trace_short=display_trace_short,
        time_sec_short=time_sec_short,
        power_peak_time_sec=float(time_sec[power_peak_i]) if z_power.size else float("nan"),
        power_peak_z=float(z_power[power_peak_i]) if z_power.size else float("nan"),
        spectrogram=spectrogram, time_downsampled=time_downsampled,
        downsampled_rate_hz=downsampled_rate_hz,
        spectrum_frequencies=spectrum_frequencies,
        fs_hz=sampling_rate_hz,
        **peak,
    )
    result["peak_units"] = PEAK_UNITS[mode]
    result["oneoverf_slope"] = float("nan")

    if mode == MODE_FIGURE:
        psd_frequencies, psd_db = compute_figure_psd(raw_segment, sampling_rate_hz)
        result["psd_frequencies"] = psd_frequencies
        result["psd_db"] = psd_db

    elif mode == MODE_PSD_1F:
        psd_frequencies, psd_db = compute_long_psd(raw_segment, sampling_rate_hz)
        fit_curve_db, slope, _intercept = fit_one_over_f(psd_frequencies, psd_db)
        residual_db = psd_db - fit_curve_db
        result["psd_frequencies"] = psd_frequencies
        result["psd_db"] = psd_db
        result["fit_db"] = fit_curve_db
        result["psd_residual_db"] = residual_db
        result["oneoverf_slope"] = slope
        # The peak reported in this mode is the residual peak, in dB above the
        # fit -- not the spectrogram peak. Same measurement code, different input.
        residual_peak = measure_band_peak(psd_frequencies, residual_db)
        result["psd_residual_smooth_db"] = residual_peak.pop("spectrum")
        result.update(residual_peak)

    return result


# ═══════════════════════════════════════════════════════════════════════════════
# Drawing
# ═══════════════════════════════════════════════════════════════════════════════


def _robust_ylim(axis, values, pad=0.10, min_span=1.0, include_zero=False):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return
    low, high = float(np.min(values)), float(np.max(values))
    if include_zero:
        low, high = min(low, 0.0), max(high, 0.0)
    span = max(high - low, min_span)
    axis.set_ylim(low - pad * span, high + pad * span)


# Share of the axis height kept free above a marked peak, so its two-line label
# is drawn inside the axes and cannot run into the panel title. Display only.
PEAK_LABEL_HEADROOM = 0.30


def _label_peak(axis, x_value, y_value, text, fontsize, arrow_linewidth):
    """
    Label a marked peak. Call after the axis limits are set. The label is placed
    a fixed distance (in points) from the marker, so it keeps clear of the marker
    at every window size, and the upper y-limit is raised if the label would
    otherwise leave the axes. Only the y-limit and the label position change;
    the plotted values do not.
    """
    y_low, y_high = axis.get_ylim()
    needed_high = (y_value - PEAK_LABEL_HEADROOM * y_low) / (1.0 - PEAK_LABEL_HEADROOM)
    if needed_high > y_high:
        axis.set_ylim(y_low, needed_high)
    x_low, x_high = axis.get_xlim()
    label_on_right = (x_value - x_low) < 0.60 * (x_high - x_low)
    axis.annotate(
        text, xy=(x_value, y_value),
        xytext=(14 if label_on_right else -14, 12), textcoords="offset points",
        ha="left" if label_on_right else "right", va="bottom",
        fontsize=fontsize, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="black", lw=arrow_linewidth))


def _add_time_context(axis, entry, x_limit_sec, for_spectrogram=False):
    """Shade the short target window and any neighboring ripples."""
    target_half_sec = float(entry.get("win_short_sec", 0.1))
    y_low, y_high = axis.get_ylim()
    z_order = 6 if for_spectrogram else 0

    axis.axvspan(-target_half_sec, target_half_sec, facecolor="#90CAF9",
                 alpha=TARGET_WINDOW_ALPHA, edgecolor="#1E88E5", linewidth=0.8,
                 zorder=z_order)
    axis.axvline(0, color=("white" if for_spectrogram else "0.25"), lw=0.85,
                 ls=":", alpha=0.9, zorder=z_order + 1)

    for key, sign, color, text in (("iri_prev", -1.0, "#42A5F5", "previous ripple"),
                                   ("iri_next", 1.0, "#FF9800", "next ripple")):
        value = entry.get(key)
        if value is None or not np.isfinite(value) or value <= 0:
            continue
        center_sec = sign * float(value)
        if abs(center_sec) > x_limit_sec:
            continue
        axis.axvspan(center_sec - NEIGHBOR_RECT_HALF_SEC, center_sec + NEIGHBOR_RECT_HALF_SEC,
                     facecolor=color, alpha=NEIGHBOR_WINDOW_ALPHA, edgecolor=color,
                     linewidth=1.1, zorder=z_order + 2)
        if for_spectrogram:
            axis.text(center_sec, 192, text, rotation=90, va="top", ha="center",
                      fontsize=7.2, color="white", fontweight="bold", zorder=z_order + 3,
                      bbox=dict(facecolor="black", alpha=0.30, edgecolor="none", pad=1.5))
    axis.set_ylim(y_low, y_high)


def _title_lines(entry, data, label):
    first_line = [
        f"{entry['subject']} | row {entry['row_idx'] + 1} | ripple {entry['ripple_idx'] + 1}",
        f"{entry['condition']} (SET {entry['set_code']}) | {entry['electrode']} | ch {entry['channel']}",
        f"Fs {entry['fs_hz']:.0f} Hz",
    ]
    if entry.get("pos_sec") is not None:
        first_line.append(f"t {entry['pos_sec']:.2f} s")
    if entry.get("iri_nearest") is not None:
        first_line.append(f"nearest IRI {entry['iri_nearest'] * 1000:.0f} ms")
    if entry.get("overlap_long"):
        first_line.append("neighbor in long window")
    elif entry.get("overlap_short"):
        first_line.append("neighbor in short window")
    if entry.get("edge_short"):
        first_line.append("short-edge flagged")
    if label:
        first_line.append(f"label: {label}")

    peak_frequency_hz = data.get("peak_freq_hz", float("nan"))
    if np.isfinite(peak_frequency_hz):
        second_line = (f"band peak {peak_frequency_hz:.1f} Hz "
                       f"({data['peak_height']:+.2f} log10/med, "
                       f"prominence {data['peak_prominence']:.2f}, "
                       f"noise z {data['peak_noise_z']:.1f})")
    else:
        second_line = "no ripple-band peak"
    return "   ".join(first_line) + "\n" + second_line


def _draw_time_panels(figure, axis_raw_full, axis_raw_zoom, axis_band, axis_power,
                      axis_spectrogram, data, entry, time_limit_sec):
    """
    Panels A-D, shared by every long-window mode:
        A1 raw, full 1 s          C Hilbert ripple power
        A2 raw, short window      D Morlet spectrogram
        B  ripple-band trace

    A1 and A2 carry the same conditioning (PANEL_A_DETREND, PANEL_A_APPLY_KAISER)
    so the pair is directly comparable. A2 is the file's own raw_seg_short, not a
    slice of A1, so the two windows can also be checked against each other.
    """
    title_kwargs = dict(fontsize=10.2, fontweight="bold")
    axis_label_kwargs = dict(fontsize=9.1)
    time_sec = data["time_sec"]
    peak_frequency_hz = data.get("peak_freq_hz", float("nan"))

    detrend_note = {"linear": "detrended", "constant": "demeaned",
                    "none": f"Kaiser beta={KAISER_BETA}"}.get(PANEL_A_DETREND, "")
    if PANEL_A_APPLY_KAISER and PANEL_A_DETREND != "none":
        detrend_note += f" + Kaiser beta={KAISER_BETA}"

    display_trace = data.get("display_trace", data["raw_kaiser"])
    axis_raw_full.plot(time_sec, display_trace, color="#C43C18", lw=1.15)
    _add_time_context(axis_raw_full, entry, time_limit_sec)
    axis_raw_full.set_title(
        f"A1  Raw, full {2 * entry['win_long_sec']:.1f} s ({detrend_note})",
        **title_kwargs)
    axis_raw_full.set_ylabel("uV", **axis_label_kwargs)
    _robust_ylim(axis_raw_full, display_trace, pad=0.08, min_span=5.0)
    axis_raw_full.set_xlim(-time_limit_sec, time_limit_sec)

    # A2: the short segment, same treatment, own y-scale so the ripple fills it.
    short_trace = data.get("display_trace_short")
    short_time = data.get("time_sec_short")
    short_half_sec = float(entry.get("win_short_sec", 0.1))
    if short_trace is None or short_time is None:
        axis_raw_zoom.text(0.5, 0.5, "short segment not loaded", ha="center",
                           va="center", fontsize=8, transform=axis_raw_zoom.transAxes)
        axis_raw_zoom.set_xticks([])
        axis_raw_zoom.set_yticks([])
    else:
        axis_raw_zoom.plot(short_time, short_trace, color="#C43C18", lw=1.15)
        axis_raw_zoom.axvline(0, color="0.25", lw=0.85, ls=":", alpha=0.9)
        _robust_ylim(axis_raw_zoom, short_trace, pad=0.08, min_span=5.0)
        axis_raw_zoom.set_xlim(-short_half_sec, short_half_sec)
        axis_raw_zoom.grid(True, alpha=0.20, linewidth=0.7)
        axis_raw_zoom.tick_params(labelsize=7.4)
        for spine in ("top", "right"):
            axis_raw_zoom.spines[spine].set_visible(False)
    axis_raw_zoom.set_title(f"A2  Raw, target +/-{short_half_sec * 1000:.0f} ms",
                            **title_kwargs)

    axis_band.plot(time_sec, data["ripple_band"], color="#7A1FA2", lw=1.15)
    _add_time_context(axis_band, entry, time_limit_sec)
    axis_band.set_title(f"B  Ripple-band trace {RIPPLE_LOW_HZ}-{RIPPLE_HIGH_HZ} Hz",
                        **title_kwargs)
    axis_band.set_ylabel("uV", **axis_label_kwargs)
    _robust_ylim(axis_band, data["ripple_band"], pad=0.10, min_span=2.0)

    axis_power.plot(time_sec, data["z_power"], color="#0B7A33", lw=1.15)
    _add_time_context(axis_power, entry, time_limit_sec)
    axis_power.axhline(0, color="0.35", lw=0.65, ls=":")
    axis_power.axhline(2, color="#D62728", lw=0.9, ls="--", alpha=0.85)
    axis_power.text(-time_limit_sec, 2, " z=2", color="#D62728", va="bottom",
                    ha="left", fontsize=7.5)
    if np.isfinite(data.get("power_peak_time_sec", float("nan"))):
        axis_power.plot(data["power_peak_time_sec"], data["power_peak_z"], "o",
                        markerfacecolor="white", markeredgecolor="#0B7A33",
                        markersize=5.0, zorder=4)
    axis_power.set_title(f"C  Hilbert ripple power (low-passed {POWER_LOWPASS_HZ} Hz)",
                         **title_kwargs)
    axis_power.set_ylabel("z", **axis_label_kwargs)
    axis_power.set_xlabel("Time from detected ripple center (s)", **axis_label_kwargs)
    _robust_ylim(axis_power, data["z_power"], pad=0.10, min_span=2.0, include_zero=True)

    for axis in (axis_raw_full, axis_band, axis_power):
        axis.set_xlim(-time_limit_sec, time_limit_sec)
        axis.grid(True, alpha=0.20, linewidth=0.7)
        axis.tick_params(labelsize=8.2)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
    axis_raw_full.tick_params(labelbottom=False)
    axis_band.tick_params(labelbottom=False)

    spectrogram = data["spectrogram"]
    time_downsampled = data["time_downsampled"]
    image = axis_spectrogram.imshow(
        spectrogram, aspect="auto", origin="lower",
        extent=[time_downsampled[0], time_downsampled[-1],
                SPECTROGRAM_FREQS_HZ[0], SPECTROGRAM_FREQS_HZ[-1]],
        cmap="inferno",
        norm=Normalize(vmin=1.0, vmax=spectrogram.max() if spectrogram.max() > 1.0 else 1.5),
        interpolation="bilinear",
    )
    _add_time_context(axis_spectrogram, entry, time_limit_sec, for_spectrogram=True)
    if np.isfinite(peak_frequency_hz):
        axis_spectrogram.axhline(peak_frequency_hz, color="white", lw=1.0, ls="--", alpha=0.90)
        axis_spectrogram.text(
            0.015, peak_frequency_hz + 4, f"peak {peak_frequency_hz:.0f} Hz",
            color="white", fontsize=7.8, fontweight="bold", ha="left", va="bottom",
            transform=axis_spectrogram.get_yaxis_transform(),
            bbox=dict(facecolor="black", alpha=0.40, edgecolor="none", pad=2))
    axis_spectrogram.set_xlim(-time_limit_sec, time_limit_sec)
    axis_spectrogram.set_ylim(2, 200)
    axis_spectrogram.set_title(
        f"D  Morlet spectrogram (cycles={SPECTROGRAM_NUM_CYCLES}, "
        f"fs_ds={data['downsampled_rate_hz']:.0f} Hz)", **title_kwargs)
    axis_spectrogram.set_xlabel("Time from detected ripple center (s)", **axis_label_kwargs)
    axis_spectrogram.set_ylabel("Frequency (Hz)", **axis_label_kwargs)
    axis_spectrogram.tick_params(labelsize=8.2)
    colorbar = figure.colorbar(image, ax=axis_spectrogram, orientation="horizontal",
                               pad=0.32, fraction=0.060, aspect=40)
    colorbar.set_label("log10 relative to median", fontsize=8.0)
    colorbar.ax.tick_params(labelsize=7.1)


def draw_qc_figure(figure, data, entry, time_limit_sec, label=None):
    """
    Panels A-F, with A split into two side-by-side traces.

        A1 raw, full 1 s   A2 raw, +/-100 ms      D Morlet spectrogram
        B  ripple-band trace                      E background-corrected spectrum
        C  Hilbert ripple power                   F peak metrics

    Panel E is NOT a Welch PSD and carries no 1/f fit. It is the spectrogram,
    median-normalized per frequency over the whole long segment, then averaged
    over +/-SPECTRUM_READ_WINDOW_SEC around t=0. Zero is background. For the
    Welch PSD with the 1/f fit drawn over it, use MODE_PSD_1F.
    """
    figure.clear()
    figure.set_facecolor("white")
    grid = gridspec.GridSpec(4, 2, figure=figure,
                             height_ratios=[0.66, 0.66, 0.66, 1.62],
                             width_ratios=[1.06, 1.00], hspace=0.72, wspace=0.30)
    figure.subplots_adjust(left=0.075, right=0.965, top=0.885, bottom=0.085)

    # Row 0 of the left column is split in two: the full second on the left, the
    # short target window on the right, both with the same conditioning.
    raw_grid = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=grid[0, 0], width_ratios=[1.9, 1.0], wspace=0.26)
    axis_raw_full = figure.add_subplot(raw_grid[0, 0])
    axis_raw_zoom = figure.add_subplot(raw_grid[0, 1])
    axis_band = figure.add_subplot(grid[1, 0], sharex=axis_raw_full)
    axis_power = figure.add_subplot(grid[2, 0], sharex=axis_raw_full)
    axis_spectrogram = figure.add_subplot(grid[3, 0])
    axis_spectrum = figure.add_subplot(grid[0:2, 1])
    axis_metrics = figure.add_subplot(grid[2:4, 1])

    title_kwargs = dict(fontsize=10.2, fontweight="bold")
    axis_label_kwargs = dict(fontsize=9.1)
    peak_frequency_hz = data.get("peak_freq_hz", float("nan"))

    figure.suptitle(_title_lines(entry, data, label), fontsize=10.0,
                    fontweight="bold", y=0.985)
    _draw_time_panels(figure, axis_raw_full, axis_raw_zoom, axis_band, axis_power,
                      axis_spectrogram, data, entry, time_limit_sec)

    view_low_hz = max(2, RIPPLE_LOW_HZ - SPECTRUM_VIEW_MARGIN_HZ)
    view_high_hz = min(200, RIPPLE_HIGH_HZ + SPECTRUM_VIEW_MARGIN_HZ)
    spectrum_frequencies = np.asarray(data["spectrum_frequencies"], dtype=float)
    spectrum_values = np.asarray(data["spectrum"], dtype=float)
    in_view = (spectrum_frequencies >= view_low_hz) & (spectrum_frequencies <= view_high_hz)

    axis_spectrum.plot(spectrum_frequencies, spectrum_values, color="#1F77B4", lw=1.7,
                       zorder=3, label=f"+/-{SPECTRUM_READ_WINDOW_SEC * 1000:.0f} ms spectrum")
    axis_spectrum.axhline(0, color="black", lw=0.9, ls=":", zorder=1)
    axis_spectrum.axvspan(RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ, alpha=0.16, color="0.55",
                          linewidth=0, zorder=0,
                          label=f"ripple band {RIPPLE_LOW_HZ}-{RIPPLE_HIGH_HZ} Hz")
    if np.isfinite(peak_frequency_hz):
        axis_spectrum.axvline(peak_frequency_hz, color="#B8860B", lw=1.2, ls="--", zorder=4)
        axis_spectrum.plot(peak_frequency_hz, data["peak_height"], "o",
                           markerfacecolor="#FFCC00", markeredgecolor="black",
                           markersize=8.5, zorder=5)
    axis_spectrum.set_xlim(view_low_hz, view_high_hz)
    _robust_ylim(axis_spectrum, spectrum_values[in_view], pad=0.14, min_span=0.5,
                 include_zero=True)
    if np.isfinite(peak_frequency_hz):
        _label_peak(axis_spectrum, peak_frequency_hz, data["peak_height"],
                    f"{peak_frequency_hz:.1f} Hz\n{data['peak_height']:+.2f}",
                    fontsize=9.0, arrow_linewidth=0.8)
    axis_spectrum.set_title(
        f"E  Background-corrected spectrum ({view_low_hz:.0f}-{view_high_hz:.0f} Hz)",
        **title_kwargs)
    axis_spectrum.set_xlabel("Frequency (Hz)", **axis_label_kwargs)
    axis_spectrum.set_ylabel("normalized power (log10 over background)", **axis_label_kwargs)
    axis_spectrum.legend(fontsize=7.8, frameon=False, loc="upper right")
    axis_spectrum.grid(True, alpha=0.20, linewidth=0.7)
    axis_spectrum.tick_params(labelsize=8.6)
    for spine in ("top", "right"):
        axis_spectrum.spines[spine].set_visible(False)

    metric_lines = [
        "Peak metrics (log10 relative to per-frequency median)",
        "",
        f"peak frequency        = {data['peak_freq_hz']:.1f} Hz",
        f"height                = {data['peak_height']:+.2f}",
        f"prominence            = {data['peak_prominence']:.2f}",
        f"margin vs outside band= {data['peak_margin']:+.2f}",
        f"noise z               = {data['peak_noise_z']:.1f}",
        f"distance to band edge = {data['peak_edge_distance_hz']:.1f} Hz",
        "",
        f"read window           = +/-{SPECTRUM_READ_WINDOW_SEC * 1000:.0f} ms",
        f"background            = {BACKGROUND_FREQ_MIN_HZ}-{BACKGROUND_FREQ_MAX_HZ} Hz,"
        f" band excluded",
        "",
        "No PASS/REVIEW verdict is issued: the",
        "thresholds it would need have not been",
        "tuned on this data.",
    ]
    axis_metrics.axis("off")
    axis_metrics.set_title("F  Peak metrics", **title_kwargs)
    axis_metrics.text(0.02, 0.96, "\n".join(metric_lines), transform=axis_metrics.transAxes,
                      va="top", ha="left", fontsize=8.2, family="monospace",
                      bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                                edgecolor="0.65", alpha=0.95))


def draw_psd_1f_figure(figure, data, entry, time_limit_sec, label=None):
    """
    The Welch PSD with its 1/f background
    fit drawn on the same axes, so a ripple that beats its own background is
    visible as separation between the two curves.

        A1 raw, full 1 s   A2 raw, +/-100 ms   D Morlet spectrogram
        B  ripple-band trace                   E Welch PSD + 1/f fit (band excluded)
        C  Hilbert ripple power                F PSD - fit residual, peak marked
                                               G residual metrics

    Metrics in this mode are in dB above the fit, not log10 over the segment
    median. The CSV records which, in peak_units.
    """
    figure.clear()
    figure.set_facecolor("white")
    grid = gridspec.GridSpec(4, 2, figure=figure,
                             height_ratios=[0.66, 0.66, 0.66, 1.62],
                             width_ratios=[1.06, 1.00], hspace=0.72, wspace=0.30)
    figure.subplots_adjust(left=0.075, right=0.965, top=0.885, bottom=0.085)

    # Row 0 of the left column is split in two: the full second on the left, the
    # short target window on the right, both with the same conditioning.
    raw_grid = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=grid[0, 0], width_ratios=[1.9, 1.0], wspace=0.26)
    axis_raw_full = figure.add_subplot(raw_grid[0, 0])
    axis_raw_zoom = figure.add_subplot(raw_grid[0, 1])
    axis_band = figure.add_subplot(grid[1, 0], sharex=axis_raw_full)
    axis_power = figure.add_subplot(grid[2, 0], sharex=axis_raw_full)
    axis_spectrogram = figure.add_subplot(grid[3, 0])
    axis_psd = figure.add_subplot(grid[0, 1])
    axis_residual = figure.add_subplot(grid[1:3, 1], sharex=axis_psd)
    axis_metrics = figure.add_subplot(grid[3, 1])

    title_kwargs = dict(fontsize=10.2, fontweight="bold")
    axis_label_kwargs = dict(fontsize=9.1)
    peak_frequency_hz = data.get("peak_freq_hz", float("nan"))

    figure.suptitle(_title_lines(entry, data, label), fontsize=10.0,
                    fontweight="bold", y=0.985)
    _draw_time_panels(figure, axis_raw_full, axis_raw_zoom, axis_band, axis_power,
                      axis_spectrogram, data, entry, time_limit_sec)

    frequencies = np.asarray(data["psd_frequencies"], dtype=float)
    psd_db = np.asarray(data["psd_db"], dtype=float)
    fit_db = np.asarray(data["fit_db"], dtype=float)
    residual_db = np.asarray(data["psd_residual_db"], dtype=float)
    in_view = ((frequencies >= LONG_PSD_FREQ_MIN_HZ)
               & (frequencies <= LONG_PSD_FREQ_MAX_HZ))

    slope_text = ("1/f fit" if not np.isfinite(data["oneoverf_slope"])
                  else f"1/f fit, slope {data['oneoverf_slope']:.1f} dB/decade")
    axis_psd.plot(frequencies, psd_db, color="#D62728", lw=1.20, label="Welch PSD", zorder=3)
    axis_psd.plot(frequencies, fit_db, color="black", lw=0.95, ls="--",
                  label=slope_text, zorder=2)
    axis_psd.axvspan(RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ, alpha=0.22, color="0.55",
                     linewidth=0, zorder=1)
    if np.isfinite(peak_frequency_hz):
        axis_psd.axvline(peak_frequency_hz, color="#B8860B", lw=1.0, ls="--", zorder=4)
    axis_psd.set_xlim(LONG_PSD_FREQ_MIN_HZ, LONG_PSD_FREQ_MAX_HZ)
    _robust_ylim(axis_psd, np.r_[psd_db[in_view], fit_db[in_view]], pad=0.08, min_span=10.0)
    axis_psd.set_title(
        f"E  PSD + 1/f background fit (delta f approx "
        f"{data['fs_hz'] / LONG_PSD_NPERSEG:.0f} Hz)", **title_kwargs)
    axis_psd.set_ylabel("dB/Hz", **axis_label_kwargs)
    axis_psd.legend(fontsize=7.5, frameon=False, loc="upper right")
    axis_psd.tick_params(labelbottom=False)

    axis_residual.plot(frequencies, residual_db, color="#1F77B4", lw=1.25,
                       label="PSD - 1/f fit", zorder=3)
    axis_residual.axhline(0, color="black", lw=0.70, ls=":", zorder=1)
    axis_residual.axvspan(RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ, alpha=0.22, color="0.55",
                          linewidth=0, zorder=0)
    if np.isfinite(peak_frequency_hz):
        axis_residual.axvline(peak_frequency_hz, color="#B8860B", lw=1.0, ls="--", zorder=4)
        axis_residual.plot(peak_frequency_hz, data["peak_height"], "o",
                           markerfacecolor="#FFCC00", markeredgecolor="black",
                           markersize=7.7, zorder=5)
    axis_residual.set_xlim(LONG_PSD_FREQ_MIN_HZ, LONG_PSD_FREQ_MAX_HZ)
    _robust_ylim(axis_residual, residual_db[in_view], pad=0.16, min_span=8.0,
                 include_zero=True)
    if np.isfinite(peak_frequency_hz):
        _label_peak(axis_residual, peak_frequency_hz, data["peak_height"],
                    f"{peak_frequency_hz:.1f} Hz\n{data['peak_height']:+.1f} dB",
                    fontsize=8.3, arrow_linewidth=0.70)
    axis_residual.set_title("F  1/f-flattened PSD residual", **title_kwargs)
    axis_residual.set_xlabel("Frequency (Hz)", **axis_label_kwargs)
    axis_residual.set_ylabel("Residual (dB)", **axis_label_kwargs)
    axis_residual.legend(fontsize=7.5, frameon=False, loc="upper right")

    for axis in (axis_psd, axis_residual):
        axis.grid(True, alpha=0.20, linewidth=0.7)
        axis.tick_params(labelsize=8.2)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)

    metric_lines = [
        f"peak = {data['peak_freq_hz']:.1f} Hz,  "
        f"height = {data['peak_height']:+.1f} dB over fit",
        f"prominence = {data['peak_prominence']:.1f} dB,  "
        f"margin vs outside band = {data['peak_margin']:+.1f} dB",
        f"noise z = {data['peak_noise_z']:.1f},  "
        f"distance to band edge = {data['peak_edge_distance_hz']:.1f} Hz",
        f"fit range {ONEOVERF_FIT_MIN_HZ}-{ONEOVERF_FIT_MAX_HZ} Hz, "
        f"{RIPPLE_LOW_HZ}-{RIPPLE_HIGH_HZ} Hz excluded from the fit",
    ]
    axis_metrics.axis("off")
    axis_metrics.set_title("G  Residual peak metrics", **title_kwargs)
    axis_metrics.text(0.02, 0.92, "\n".join(metric_lines), transform=axis_metrics.transAxes,
                      va="top", ha="left", fontsize=8.0, family="monospace",
                      bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                                edgecolor="0.65", alpha=0.95))


def draw_example_figure(figure, data, entry, label=None):
    """
    v4's 5-panel example-event figure, on the short window, with no 1/f removal.
    This is the publication-facing view; the QC view is the curation one.
    """
    figure.clear()
    figure.set_facecolor("white")
    grid = gridspec.GridSpec(3, 2, figure=figure, width_ratios=[1, 1.1],
                             height_ratios=[1, 1, 1], hspace=0.55, wspace=0.28)
    axis_raw = figure.add_subplot(grid[0, 0])
    axis_band = figure.add_subplot(grid[1, 0], sharex=axis_raw)
    axis_power = figure.add_subplot(grid[2, 0], sharex=axis_raw)
    axis_spectrogram = figure.add_subplot(grid[0:2, 1])
    axis_psd = figure.add_subplot(grid[2, 1])

    title_kwargs = dict(fontsize=11, fontweight="bold")
    time_sec = data["time_sec"]
    time_downsampled = data["time_downsampled"]
    time_limit_sec = min(abs(time_sec[0]), abs(time_sec[-1]),
                         abs(time_downsampled[0]), abs(time_downsampled[-1]),
                         FIGURE_MODE_TIME_LIMIT_SEC)

    subtitle = (f"{entry['subject']} | {entry['condition']} | {entry['electrode']} "
                f"ch{entry['channel']} | row {entry['row_idx'] + 1}, "
                f"ripple {entry['ripple_idx'] + 1}")
    heading = f"Ripple {entry['ripple_idx'] + 1}" + (f" - {label}" if label else "")
    figure.suptitle(f"{heading}\n{subtitle}", fontsize=13, fontweight="bold", y=0.995)

    axis_raw.plot(time_sec, data["raw_kaiser"], color="#CC3300", lw=1.3)
    axis_raw.set_title(f"Raw (Kaiser beta={KAISER_BETA})", **title_kwargs)
    axis_raw.set_ylabel("uV", **title_kwargs)

    axis_band.plot(time_sec, data["ripple_band"], color="#7700BB", lw=1.3)
    axis_band.set_title(f"Bandpassed ({RIPPLE_LOW_HZ}-{RIPPLE_HIGH_HZ} Hz)", **title_kwargs)
    axis_band.set_ylabel("uV", **title_kwargs)

    axis_power.plot(time_sec, data["z_power"], color="#006600", lw=1.3)
    axis_power.set_title("Normalized Power (z-scored Hilbert)", **title_kwargs)
    axis_power.set_ylabel("z", **title_kwargs)
    axis_power.set_xlabel("Time rel. to SWR peak (s)", **title_kwargs)

    for axis in (axis_raw, axis_band, axis_power):
        axis.set_xlim(-time_limit_sec, time_limit_sec)
        axis.grid(True, alpha=0.3)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
    axis_raw.tick_params(labelbottom=False)
    axis_band.tick_params(labelbottom=False)
    axis_power.xaxis.set_major_locator(MaxNLocator(nbins=5))

    spectrogram = data["spectrogram"]
    image = axis_spectrogram.imshow(
        spectrogram, aspect="auto", origin="lower",
        extent=[time_downsampled[0], time_downsampled[-1],
                SPECTROGRAM_FREQS_HZ[0], SPECTROGRAM_FREQS_HZ[-1]],
        cmap="inferno",
        norm=Normalize(vmin=1.0, vmax=spectrogram.max() if spectrogram.max() > 1.0 else 1.5),
        interpolation="bilinear")
    axis_spectrogram.set_xlim(-time_limit_sec, time_limit_sec)
    axis_spectrogram.xaxis.set_major_locator(MaxNLocator(nbins=5))
    axis_spectrogram.set_ylim(2, 200)
    axis_spectrogram.set_title("Spectrogram (Morlet, median-norm log10)", **title_kwargs)
    axis_spectrogram.set_xlabel("Time rel. to SWR peak (s)", **title_kwargs)
    axis_spectrogram.set_ylabel("Frequency (Hz)", **title_kwargs)
    colorbar = figure.colorbar(image, ax=axis_spectrogram, pad=0.02, fraction=0.04)
    colorbar.set_label("log10 rel. to median", fontsize=9)
    colorbar.ax.tick_params(labelsize=8)

    axis_psd.plot(data["psd_frequencies"], data["psd_db"], color="red", lw=1.4,
                  marker=".", markersize=3, markerfacecolor="red", markeredgewidth=0)
    axis_psd.axvspan(RIPPLE_LOW_HZ, RIPPLE_HIGH_HZ, alpha=0.5, color=(0.5, 0.5, 0.5),
                     linewidth=0)
    axis_psd.set_xlim(FIGURE_PSD_FREQ_MIN_HZ, FIGURE_PSD_FREQ_MAX_HZ)
    axis_psd.set_ylim(FIGURE_PSD_YMIN_DB, FIGURE_PSD_YMAX_DB)
    axis_psd.set_title(f"PSD (Welch, delta f={entry['fs_hz'] / FIGURE_PSD_NFFT:.0f} Hz)",
                       **title_kwargs)
    axis_psd.set_xlabel("Frequency (Hz)", **title_kwargs)
    axis_psd.set_ylabel("dB/Hz", **title_kwargs)
    for spine in ("top", "right"):
        axis_psd.spines[spine].set_visible(False)


def draw_event(figure, data, entry, mode, label=None):
    """Single entry point used by both front ends."""
    if mode == MODE_FIGURE:
        draw_example_figure(figure, data, entry, label=label)
    elif mode == MODE_PSD_1F:
        draw_psd_1f_figure(figure, data, entry, entry["win_long_sec"], label=label)
    else:
        draw_qc_figure(figure, data, entry, entry["win_long_sec"], label=label)


# ═══════════════════════════════════════════════════════════════════════════════
# Classifications, keyed by subject + row + ripple (note b)
# ═══════════════════════════════════════════════════════════════════════════════


def label_key(entry):
    return f"{entry['subject']}|{entry['row_idx']}|{entry['ripple_idx']}"


def output_dir_for(mat_path):
    return OUTPUT_ROOT / Path(mat_path).stem


def csv_path_for(mat_path):
    return output_dir_for(mat_path) / "classifications.csv"


def read_classifications(csv_path):
    if not Path(csv_path).exists():
        return {}
    rows_by_key = {}
    with open(csv_path, newline="") as handle:
        for row in csv.DictReader(handle):
            try:
                key = f"{row['subject']}|{int(row['row_idx'])}|{int(row['ripple_idx'])}"
            except (KeyError, ValueError):
                continue
            rows_by_key[key] = row
    return rows_by_key


def write_classifications(csv_path, rows_by_key):
    Path(csv_path).parent.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for key in sorted(rows_by_key,
                          key=lambda k: (k.split("|")[0], int(k.split("|")[1]),
                                         int(k.split("|")[2]))):
            writer.writerow(rows_by_key[key])


def classification_row(entry, data, label, mat_path, mode):
    def milliseconds(value):
        return "" if value is None else f"{value * 1000:.3f}"

    return {
        "subject": entry["subject"],
        "row_idx": entry["row_idx"],
        "ripple_idx": entry["ripple_idx"],
        "condition": entry["condition"],
        "set_code": entry["set_code"],
        "electrode": entry["electrode"],
        "channel": entry["channel"],
        "label": label,
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "mat_file": Path(mat_path).name,
        "mode": mode,
        "fs_hz": f"{entry['fs_hz']:.0f}",
        "pos_sec": "" if entry["pos_sec"] is None else f"{entry['pos_sec']:.6f}",
        "peak_smp": "" if entry["peak_smp"] is None else f"{entry['peak_smp']:.0f}",
        "iri_prev_ms": milliseconds(entry["iri_prev"]),
        "iri_next_ms": milliseconds(entry["iri_next"]),
        "iri_nearest_ms": milliseconds(entry["iri_nearest"]),
        "overlap_short": int(entry["overlap_short"]),
        "overlap_long": int(entry["overlap_long"]),
        "edge_short": int(entry["edge_short"]),
        "peak_freq_hz": f"{data['peak_freq_hz']:.6g}",
        "peak_height": f"{data['peak_height']:.6g}",
        "peak_units": data.get("peak_units", PEAK_UNITS.get(mode, "")),
        "peak_prominence": f"{data['peak_prominence']:.6g}",
        "peak_margin": f"{data['peak_margin']:.6g}",
        "peak_noise_z": f"{data['peak_noise_z']:.6g}",
        "peak_edge_distance_hz": f"{data['peak_edge_distance_hz']:.6g}",
        "oneoverf_slope_db_per_decade": (
            "" if not np.isfinite(data.get("oneoverf_slope", float("nan")))
            else f"{data['oneoverf_slope']:.6g}"),
        "power_peak_time_ms": f"{data['power_peak_time_sec'] * 1000:.6g}",
        "power_peak_z": f"{data['power_peak_z']:.6g}",
        "spectrum_read_window_ms": f"{SPECTRUM_READ_WINDOW_SEC * 1000:.0f}",
    }


def mode_tag(mode):
    """Short filename tag, so the modes never overwrite each other's export."""
    return {MODE_FIGURE: "fig", MODE_PSD_1F: "psd1f"}.get(mode, "qc")


def save_event_figure(figure, entry, label, mat_path, mode, formats=FORMATS_ON_LABEL):
    """
    Write the current figure. Stale exports of the same event, same mode, under a
    different label are removed first, so one event never has two files per mode.
    The mode tag is part of the name: the QC view and the example-event view are
    different pictures and must not overwrite one another.
    """
    safe_label = label.replace(" ", "_")
    tag = mode_tag(mode)
    stem = (f"{entry['subject']}_row{entry['row_idx'] + 1:03d}"
            f"_rip{entry['ripple_idx'] + 1:05d}_{tag}")
    written = []
    for file_format in formats:
        directory = output_dir_for(mat_path) / file_format
        directory.mkdir(parents=True, exist_ok=True)
        for stale in directory.glob(f"{stem}_*.{file_format}"):
            try:
                stale.unlink()
            except OSError:
                pass
        path = directory / f"{stem}_{safe_label}.{file_format}"
        if file_format == "png":
            figure.savefig(path, format="png", dpi=PNG_DPI, bbox_inches="tight",
                           facecolor="white")
        else:
            figure.savefig(path, format=file_format, bbox_inches="tight",
                           facecolor="white")
        written.append(path)
    return written
