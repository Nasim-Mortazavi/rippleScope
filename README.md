# RippleScope

A Python toolbox to detect sharp-wave ripples in human intracranial EEG, look at each one, and label it.

![The RippleScope window](docs/ripplescope_gui.png)

(The picture shows a made-up recording.)

## What it does

- **Curation interface** (Python): shows one detected event at a time and saves your label.
- **Detector** (Python): finds ripples in one channel, with the same steps and the same results as the MATLAB pipeline.
- **Filters** (Python): line-noise removal, 1 Hz high-pass and 250 Hz low-pass.
- **Original pipeline** (MATLAB): also included. It adds two steps that need the whole electrode: rejection by the reference contact and rejection near epileptic discharges.

## Start

You need Python 3.11 or newer. It was tested with Python 3.12.

```bash
git clone https://github.com/Nasim-Mortazavi/rippleScope.git
cd rippleScope
pip install -r requirements.txt
python ripplescope_gui.py
```

It opens a simulated recording, so you can try it without any data. To open your own file, press **Open .mat** or run:

```bash
python ripplescope_gui.py --mat path/to/your_file.mat
```

## Use

| Key | Action |
|---|---|
| ← / → | previous / next event |
| Home / End | first / last event |
| 1 | SWR (sharp wave and ripple) |
| 2 | Ripple ONLY (no sharp wave) |
| 3 | Doubt |
| 4 | NOT SWR |
| 5 | For Later |
| Ctrl+O | open a file |
| Ctrl+S | save the figure (PNG, SVG, PDF) |
| Ctrl+Shift+S | save the whole window (editable SVG, PNG) |

On a Mac, use Cmd in place of Ctrl.

There are three views:

- **QC**: the 1 s around the event, with the spectrum relative to that second.
- **PSD + 1/f**: the same 1 s, with the spectrum relative to a fitted 1/f line.
- **Figure**: only the 200 ms around the event.

Labels are saved to `output/<file name>/classifications.csv`, with a picture of each labeled event beside it. A new label replaces the old one. The numbers in the window are only shown; they never accept or reject an event.

The whole labeling pass is drawn in [docs/curation_workflow.svg](docs/curation_workflow.svg).

## Your own data

The interface reads a MATLAB file with one variable, `all_subs_wave_data`. Save it with `-v7`; files saved with `-v7.3` do not open.

```
all_subs_wave_data.<subject>
    .Fs                sampling rate (Hz)
    .win_short_sec     0.10
    .win_long_sec      0.50
    .wave_data         struct array, one element per contact and condition:
        .subject  .ElNames  .Channel_no  .condition  .SET
        .Pos_sec  .peak_smp                  time and sample of each ripple peak
        .iri_prev  .iri_next                 seconds to the previous / next ripple (NaN if none)
        .edge_flag_short  .edge_flag_long    1 if the window runs past the recording
        .raw_seg_short  .raw_seg_long        cells: the signal (uV) around each peak
```

`condition` is `SegEG` (task) or `SegBL` (rest). Rows marked `SegAG` are skipped.

[examples/make_simulated_recording.py](examples/make_simulated_recording.py) is a complete example: it makes a signal, runs the detector, and writes this file.

## Detect ripples in Python

```python
import sys
sys.path += ["filters", "detector"]
from st02_st03 import preprocess
from ripplescope_detector import detect_ripples

clean = preprocess(raw, fs)          # raw: one channel, 1-D; fs: 2048 or 2000 Hz
ripples = detect_ripples(clean, fs)
print(ripples["peak_time_s"], ripples["dur_s"])
```

| Step | Rule | Python | MATLAB |
|---|---|---|---|
| Band-pass | 70 to 180 Hz | yes | yes |
| Power | squared envelope, smoothed, in SD above the mean of the clipped signal | yes | yes |
| Candidates | peak above 4 SD, at least 30 ms apart | yes | yes |
| Noise | peak not inside a stretch where the raw signal passes 5 robust SD | yes | yes |
| Reference contact | no ripple on the reference contact within 10 ms | no | yes |
| Epileptic discharges | no discharge within 50 ms | no | yes |
| Duration | 20 to 200 ms above 2 SD | yes | yes |
| Very high peaks | peak at most 7 SD | yes | yes |

## MATLAB pipeline

The files are in `matlab_pipeline/`. Run them in this order:

| # | File | Does |
|---|---|---|
| 1 | `St02_hpc_TODs_PowerLineRemove.m` | removes line noise |
| 2 | `St03_hpc_TODs_RawBP.m` | 1 Hz high-pass, 250 Hz low-pass |
| 3 | `St07_hpc_TODs_Ripple_BPFilter.m` | ripple band-pass |
| 4 | `St08_hpc_TODs_FindRipples_final.m` | finds candidate ripples |
| 5 | `St10_hpc_Janca_IEDdetection.m` | finds epileptic discharges |
| 6 | `run_pipeline_subject.m` | noise, reference, discharge and duration steps |
| 7 | `write_qc_cleaned.m` | removes peaks above 7 SD |
| 8 | `run_cleanQC_seg.m` | cuts the windows around each ripple |

Before you run it:

- Change the lines marked `EDIT`: folders, participants and sampling rates. The St scripts have the sampling rate at the top.
- The St scripts work on variables in the MATLAB workspace and save nothing. `run_pipeline_subject.m` reads their results from `.mat` files; the names are listed in its loading section.
- Between steps 2 and 3 the signals are re-referenced. That step is not included; its result is the variable `St05_hpc_EEG`.
- You need EEGLAB, the Signal Processing Toolbox and the Statistics Toolbox.
- Put the two files below in the same folder. They were written by others and are not included here.

| File | Source |
|---|---|
| `robustMean.m` | [u-track](https://github.com/DanuserLab/u-track), Danuser Lab (GPL-3.0). `robust_mean` in the Python detector follows it. |
| `spike_detector_hilbert_v23.m` | Janca et al. (2015), Brain Topography 28(1), 172-183. [doi:10.1007/s10548-014-0379-1](https://doi.org/10.1007/s10548-014-0379-1) |

## Folders

| Folder | Contents |
|---|---|
| `detector/` | Python detector |
| `filters/` | Python line-noise and band filters |
| `examples/` | the simulated recording and the script that makes it |
| `matlab_pipeline/` | original MATLAB pipeline |
| `matlab_old/` | the first RippleScope interface, in MATLAB (no longer updated) |
| `docs/` | picture of the window and drawing of the workflow |

## License

Copyright (C) 2026 Nasim Mortazavi. RippleScope is free software under the [GNU General Public License v3.0](LICENSE).
