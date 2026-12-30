"""
make_simulated_recording.py
===========================
Makes examples/simulated_recording.mat, the file RippleScope opens at start.

Everything in it is computer-generated. No participant's recording is used.

For each simulated contact:
    1. make a background signal with a 1/f-like spectrum
    2. add events at random times: ripples with a sharp wave, ripples alone, and
       short sharp transients that are not ripples
    3. run the RippleScope detector (detector/ripplescope_detector.py) on it
    4. cut the +/-100 ms and +/-500 ms windows around every detected event
    5. save them in the layout the interface reads (see README.md)

Run
---
    python examples/make_simulated_recording.py
"""
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "detector"))
from ripplescope_detector import detect_ripples  # noqa: E402

OUTPUT_PATH = HERE / "simulated_recording.mat"
SEED = 7

WIN_SHORT_SEC = 0.10
WIN_LONG_SEC = 0.50

# name in the file, sampling rate (Hz), electrode names, contacts per electrode
SUBJECTS = [("SimA", 2048, ("LHPC", "RHPC"), (1, 2)),
            ("SimB", 2000, ("LHPC",), (1, 2))]
# condition name, length of the simulated recording (s)
CONDITIONS = [("SegEG", 120), ("SegBL", 60)]

EVENTS_PER_MINUTE = 14
# share of each event type
EVENT_TYPES = {"sharp wave + ripple": 0.65, "ripple only": 0.20, "transient": 0.15}


def background(n_samples, fs, rng):
    """Noise whose power falls as 1/f^2 above 2 Hz, 35 uV SD, plus a 1 uV white floor.
    Returned as two parts, below and above 50 Hz."""
    freqs = np.fft.rfftfreq(n_samples, 1 / fs)
    spectrum = rng.standard_normal(freqs.size) + 1j * rng.standard_normal(freqs.size)
    spectrum *= 1 / np.maximum(freqs, 2.0)
    spectrum[0] = 0
    signal = np.fft.irfft(spectrum, n_samples)
    signal = 35 * signal / signal.std() + rng.standard_normal(n_samples)
    slow = np.fft.irfft(np.fft.rfft(signal) * (freqs < 50), n_samples)
    return slow, signal - slow


def event_times(duration_sec, n_events, rng):
    """Random times, at least 0.25 s apart, so some events have a neighbor in view."""
    times = []
    while len(times) < n_events:
        candidate = rng.uniform(0.2, duration_sec - 0.2)
        if all(abs(candidate - other) > 0.25 for other in times):
            times.append(candidate)
    return sorted(times)


def add_event(slow, fast, fs, center_sec, kind, rng):
    t = np.arange(slow.size) / fs - center_sec
    near = np.abs(t) < 0.3
    t = t[near]
    if kind == "transient":
        width = rng.uniform(0.002, 0.003)
        fast[near] += rng.uniform(25, 40) * np.exp(-t ** 2 / (2 * width ** 2))
        return
    # The fast background is turned down under the ripple, so that the ripple's
    # strength is set here and not by the noise it happens to land on. 11 uV puts
    # most peaks inside the detector's accepted range (4 to 7 SD).
    fast[near] *= 1 - 0.8 * np.exp(-t ** 2 / (2 * 0.04 ** 2))
    frequency = rng.uniform(85, 130)
    width = rng.uniform(0.015, 0.022)
    amplitude = rng.uniform(10.2, 11.8)
    fast[near] += (amplitude * np.exp(-t ** 2 / (2 * width ** 2))
                   * np.cos(2 * np.pi * frequency * t + rng.uniform(0, 2 * np.pi)))
    if kind == "sharp wave + ripple":
        width = rng.uniform(0.022, 0.035)
        slow[near] -= rng.uniform(70, 130) * np.exp(-(t - 0.01) ** 2 / (2 * width ** 2))


def simulate_channel(duration_sec, fs, rng):
    """One contact. Returns the signal and the list of (time, kind) put into it."""
    slow, fast = background(int(duration_sec * fs), fs, rng)
    n_events = int(round(EVENTS_PER_MINUTE * duration_sec / 60))
    truth = []
    for center_sec in event_times(duration_sec, n_events, rng):
        kind = str(rng.choice(list(EVENT_TYPES), p=list(EVENT_TYPES.values())))
        add_event(slow, fast, fs, center_sec, kind, rng)
        truth.append((center_sec, kind))
    return slow + fast, truth


def cut_windows(signal, peak_smp, half_width):
    """Window around each peak (1-based sample numbers, as in MATLAB). A window that
    runs past the recording is filled with NaN and flagged."""
    segments = np.empty((len(peak_smp), 1), dtype=object)
    edge = np.zeros((len(peak_smp), 1), dtype=np.uint8)
    for i, smp in enumerate(peak_smp):
        first, last = smp - 1 - half_width, smp - 1 + half_width
        if first < 0 or last >= signal.size:
            segments[i, 0] = np.full((1, 2 * half_width + 1), np.nan, dtype=np.float32)
            edge[i] = 1
        else:
            segments[i, 0] = signal[None, first:last + 1].astype(np.float32)
    return segments, edge


def make_row(subject, electrode, channel, condition, set_code, signal, fs):
    found = detect_ripples(signal, fs)
    pos_sec = found["peak_time_s"]
    if pos_sec.size == 0:
        return None
    peak_smp = np.floor(pos_sec * fs + 0.5).astype(int)
    interval = np.diff(pos_sec)
    raw_short, edge_short = cut_windows(signal, peak_smp, round(WIN_SHORT_SEC * fs))
    raw_long, edge_long = cut_windows(signal, peak_smp, round(WIN_LONG_SEC * fs))
    return {
        "subject": subject, "condition": condition, "ElNames": electrode,
        "Channel_no": float(channel), "SET": float(set_code),
        "Pos_sec": pos_sec[:, None], "peak_smp": peak_smp[:, None].astype(float),
        "iri_prev": np.r_[np.nan, interval][:, None], "iri_next": np.r_[interval, np.nan][:, None],
        "edge_flag_short": edge_short, "edge_flag_long": edge_long,
        "raw_seg_short": raw_short, "raw_seg_long": raw_long,
    }


def to_struct_array(rows):
    array = np.empty((1, len(rows)), dtype=[(name, object) for name in rows[0]])
    for i, row in enumerate(rows):
        for name, value in row.items():
            array[0, i][name] = value
    return array


def main():
    rng = np.random.default_rng(SEED)
    all_subjects = {}
    for subject, fs, electrodes, channels in SUBJECTS:
        rows, set_code = [], 0
        for electrode in electrodes:
            for condition, duration_sec in CONDITIONS:
                set_code += 1
                for channel in channels:
                    signal, truth = simulate_channel(duration_sec, fs, rng)
                    row = make_row(subject, electrode, channel, condition, set_code, signal, fs)
                    n_found = 0 if row is None else len(row["Pos_sec"])
                    print(f"{subject}  {electrode} contact {channel}  {condition}: "
                          f"{len(truth)} events put in, {n_found} detected")
                    if row is not None:
                        rows.append(row)
        all_subjects[subject] = {"Fs": float(fs), "win_short_sec": WIN_SHORT_SEC,
                                 "win_long_sec": WIN_LONG_SEC, "wave_data": to_struct_array(rows)}
    sio.savemat(OUTPUT_PATH, {"all_subs_wave_data": all_subjects}, do_compression=True)
    print(f"saved {OUTPUT_PATH.name} ({OUTPUT_PATH.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
