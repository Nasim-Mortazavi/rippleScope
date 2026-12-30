# RippleScope

A MATLAB GUI for reviewing and hand-labelling hippocampal sharp-wave ripples
(SWRs), one detected event at a time.

(This repository was called `SWR_GUI` before.)

## What it does

- Shows six plots for each event: raw signal, detected SWR on the band-passed
  signal, band-passed signal, spectrogram, normalized power and PSD.
- Labels each event as SWR, NOT SWR, DOUBTED or Ripple ONLY, then moves on to
  the next one.
- Marks events to come back to later.
- Saves the labels to a `.mat` file.

## Start

Put `rippleScope.m` on the MATLAB path and run:

```matlab
rippleScope
```

Click **Load Data** and choose three `.mat` files, in this order:

| File | Contents | Size of each variable |
| --- | --- | --- |
| 1 | raw, band-passed and power, as the first three variables | events × samples |
| 2 | spectrogram, as the first variable | frequency × time × events |
| 3 | PSD, as the first variable | events × frequency |

## Keys

| Key | Action |
| --- | --- |
| → / ← | next / previous event |
| 1 | SWR |
| 2 | NOT SWR |
| 3 | DOUBTED |
| 4 | Ripple ONLY |

## Output

**Save Results** writes one `.mat` file with:

- `labels`: the label of each event
- `saveList`: indices of events labelled SWR or Ripple ONLY
- `forLaterList`: indices of events marked For Later
