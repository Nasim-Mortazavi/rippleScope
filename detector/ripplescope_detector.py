# -*- coding: utf-8 -*-
"""
RippleScope ripple detector in Python, ported from the MATLAB pipeline.

One function, detect_ripples(raw, fs), runs the RippleScope steps on ONE channel, in the order
of the MATLAB pipeline. Each step names the MATLAB lines it ports (folder ../matlab_pipeline;
robustMean.m is third-party, see the README there):

  St07   band-pass 70-180 Hz        St07_hpc_TODs_Ripple_BPFilter.m:1-7
         EEGLAB pop_firws: windowed-sinc FIR, order 1000, Kaiser window beta 5.653,
         'minphase' 0; applied once by firfilt with the group delay removed (zero phase).
  St08   envelope and power         St08_hpc_TODs_FindRipples_final.m:24-25
         clip at robust mean + 4 robust SD of the envelope (robustMean.m, k = 4)    St08:27-32
         low-pass 40/50 Hz (designfilt kaiserwin), filtfilt on power and clipped power St08:6-10, 35-36
         NormalizedPower = (LP power - mean(LP clipped)) / std(LP clipped, N-1)     St08:38-42
         candidates = findpeaks(NormalizedPower, (1:N)/Fs,
                                'MinPeakDistance', 0.03, 'MinPeakHeight', 4)        St08:63, 76, 84-85
  Step 1 noise intervals: demeaned raw signal, |x| > 5 robust SD (robustMean k = 4)
                                    run_pipeline_subject.m:43, 151-158, 390-392
  Step 2 drop a candidate whose peak lies inside a noise interval   run_pipeline_subject.m:173-180
  Step 3 reference-contact rejection   NOT APPLIED: needs the other contacts of the electrode.
  Step 4 IED rejection                 NOT APPLIED: needs an IED detector on the electrode.
  Step 5 walk out from the peak while NormalizedPower > 2; keep 0.02 s < dur < 0.2 s
                                    run_pipeline_subject.m:46-48, 233-240
  QC-1   keep peaks with NormalizedPower <= 7                        write_qc_cleaned.m:29, 70-71

Notes
  - Sampling rates: 2048 and 2000 Hz only, because the low-pass coefficients are MATLAB's own
    (R2023b designfilt), exported by make_lowpass_coefficients.m for those two rates.
  - Checked against MATLAB on three test signals: same ripples, same peak samples, same edges.
    The band-pass is rebuilt from the EEGLAB design; its coefficients match EEGLAB's to 1e-16.
  - The MATLAB pipeline normalises over a whole condition recording of one contact. Here the
    caller decides what one call covers.
"""
import os
import numpy as np
from scipy.signal import hilbert, lfilter, lfilter_zi, fftconvolve

HERE = os.path.dirname(os.path.abspath(__file__))

RIPPLE_BAND_HZ      = (70.0, 180.0)   # St07:1, St08:5
BANDPASS_ORDER      = 1000            # St07:4
BANDPASS_KAISER     = 5.653           # St07:3
CLIP_K              = 4.0             # St08:12 ripple_threshold(2), used in St08:28-29
PEAK_THRESHOLD      = 4.0             # St08:85
MIN_PEAK_DISTANCE_S = 0.03            # St08:63
RAW_SIGMA_K         = 5.0             # run_pipeline_subject.m:43 rawSigmaK
BOUNDARY_THRESHOLD  = 2.0             # run_pipeline_subject.m:46 powThr
DUR_MIN_S           = 0.020           # run_pipeline_subject.m:47 durMin
DUR_MAX_S           = 0.200           # run_pipeline_subject.m:48 durMax
PEAK_MAX            = 7.0             # write_qc_cleaned.m:29 PK7

_LOWPASS = {}
_BANDPASS = {}


# ---------------------------------------------------------------- filters
def lowpass_coefficients(fs):
    key = int(round(fs))
    if key not in (2048, 2000) or abs(fs - key) > 1e-9:
        raise ValueError(f"no RippleScope low-pass exported for fs = {fs} Hz (have 2048 and 2000)")
    if key not in _LOWPASS:
        _LOWPASS[key] = np.loadtxt(os.path.join(HERE, f"lowpass_coefficients_fs{key}.txt"))
    return _LOWPASS[key]


def bandpass_coefficients(fs):
    """EEGLAB firws(1000, [70 180]/(fs/2), 'bandpass', kaiser(1001, 5.653)), rebuilt."""
    key = float(fs)
    if key not in _BANDPASS:
        m = np.arange(-BANDPASS_ORDER / 2, BANDPASS_ORDER / 2 + 1)
        w = np.kaiser(BANDPASS_ORDER + 1, BANDPASS_KAISER)

        def fkernel(f):                      # f in cycles per sample (firws halves f/Nyquist)
            b = np.empty(m.size)
            b[m == 0] = 2 * np.pi * f
            b[m != 0] = np.sin(2 * np.pi * f * m[m != 0]) / m[m != 0]
            b = b * w
            return b / b.sum()

        def fspecinv(b):
            b = -b.copy()
            b[(b.size - 1) // 2] += 1.0
            return b

        f1 = RIPPLE_BAND_HZ[0] / fs          # = (70 / (fs/2)) / 2
        f2 = RIPPLE_BAND_HZ[1] / fs
        _BANDPASS[key] = fspecinv(fkernel(f1) + fspecinv(fkernel(f2)))
    return _BANDPASS[key]


def firfilt_zero_phase(b, x):
    """EEGLAB firfilt: one pass of a linear-phase FIR with the group delay removed;
    the signal is padded with its first and last sample."""
    d = (b.size - 1) // 2
    xp = np.concatenate([np.full(d, x[0]), x, np.full(d, x[-1])])
    return fftconvolve(xp, b, mode="valid")


def matlab_filtfilt_direct(b, x):
    """MATLAB filtfilt for an FIR (a = 1): odd reflection of 3*(nb-1) samples at each end,
    initial conditions scaled to the first sample, forward then backward. Direct form (slow)."""
    nfact = 3 * (b.size - 1)
    if x.size <= nfact:
        raise ValueError("signal shorter than 3 x filter order")
    xp = np.concatenate([2 * x[0] - x[nfact:0:-1], x, 2 * x[-1] - x[-2:-nfact - 2:-1]])
    zi = lfilter_zi(b, [1.0])
    y, _ = lfilter(b, [1.0], xp, zi=zi * xp[0])
    y = y[::-1]
    y, _ = lfilter(b, [1.0], y, zi=zi * y[0])
    return y[::-1][nfact:-nfact]


def matlab_filtfilt(b, x):
    """The same as matlab_filtfilt_direct, by FFT convolution. For an FIR, the steady-state initial
    conditions scaled to the first sample are the filter's memory of a constant past equal to that
    sample, so each pass is a convolution of the signal preceded by nb-1 copies of its first sample.
    Checked against the direct form and against MATLAB."""
    nfact = 3 * (b.size - 1)
    if x.size <= nfact:
        raise ValueError("signal shorter than 3 x filter order")
    xp = np.concatenate([2 * x[0] - x[nfact:0:-1], x, 2 * x[-1] - x[-2:-nfact - 2:-1]])
    pad = b.size - 1
    y = fftconvolve(np.concatenate([np.full(pad, xp[0]), xp]), b, mode="valid")
    y = y[::-1]
    y = fftconvolve(np.concatenate([np.full(pad, y[0]), y]), b, mode="valid")
    return y[::-1][nfact:-nfact]


# ---------------------------------------------------------------- robustMean.m (vector branch, fit = 0)
def robust_mean(x, k=4.0):
    """robustMean.m lines 89-120: centre = median; inliers where
    (x - median)^2 / (1.4826^2 * median((x - median)^2)) <= k^2;
    mean = mean of inliers; SD = sqrt(sum of inlier squared residuals / (n_inliers - 4))."""
    x = np.asarray(x, dtype=float)
    med = np.median(x)
    res2 = (x - med) ** 2
    med_res2 = max(np.median(res2), np.finfo(float).eps)
    inlier = res2 / (1.4826 ** 2 * med_res2) <= k ** 2
    n_in = int(inlier.sum())
    sd = np.sqrt(res2[inlier].sum() / (n_in - 4)) if n_in > 4 else np.nan
    return float(x[inlier].mean()), float(sd)


# ---------------------------------------------------------------- MATLAB findpeaks (R2023b algorithm)
def matlab_findpeaks(y, x, min_peak_height, min_peak_distance):
    """Local maxima as MATLAB finds them (flat tops: first sample; ends excluded),
    keep y > MinPeakHeight, then MinPeakDistance in x units: going from the tallest peak down,
    every other peak with x within +/- distance (inclusive) is dropped. Returns 0-based indices."""
    y = np.asarray(y, dtype=float)
    yt = np.concatenate([[np.nan], y, [np.nan]])
    it = np.arange(yt.size)
    finite = ~np.isnan(yt)
    neq = np.concatenate([[0], 1 + np.where((yt[:-1] != yt[1:]) & (finite[:-1] | finite[1:]))[0]])
    it = it[neq]
    with np.errstate(invalid="ignore"):
        s = np.sign(np.diff(yt[it]))
        imax = 1 + np.where(np.diff(s) < 0)[0]
    ipk = it[imax] - 1                                  # 0-based index into y
    ipk = ipk[y[ipk] > min_peak_height]
    if ipk.size == 0 or min_peak_distance <= 0:
        return ipk
    pks, locs = y[ipk], x[ipk]
    order = np.argsort(-pks, kind="stable")             # MATLAB sort 'descend' is stable
    lt = locs[order]
    idelete = np.zeros(lt.size, dtype=bool)
    for i in range(lt.size):
        if not idelete[i]:
            idelete |= (lt >= lt[i] - min_peak_distance) & (lt <= lt[i] + min_peak_distance)
            idelete[i] = False
    return ipk[np.sort(order[~idelete])]


def _local_runs(mask):
    """run_pipeline_subject.m:390-392, 1-based [start; stop] (stop inclusive)."""
    e = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return np.where(e == 1)[0] + 1, np.where(e == -1)[0]


def _matlab_round(v):
    return np.floor(np.asarray(v) + 0.5).astype(np.int64)   # positive values only


# ---------------------------------------------------------------- the detector
def detect_ripples(raw, fs, return_signals=False):
    """Run the RippleScope steps on one channel. raw: 1-D broadband signal; fs: 2048 or 2000 Hz.

    Returns a dict:
      peak_index   0-based sample of each final ripple peak (MATLAB Pos_sec = (peak_index+1)/fs)
      peak_time_s  MATLAB Pos_sec
      peak_value   NormalizedPower at the peak (MATLAB Peaks)
      beg_smp, fin_smp  MATLAB Step 5 samples (1-based, as stored in S5); dur_s = (fin-beg)/fs
      counts       events left after each step
      stats        clip and normalisation statistics
    """
    raw = np.asarray(raw, dtype=float)
    n = raw.size
    # St07
    bp = firfilt_zero_phase(bandpass_coefficients(fs), raw)
    # St08:24-42
    env = np.abs(hilbert(bp))
    power = env ** 2
    robust_avg, robust_std = robust_mean(env, CLIP_K)
    top_lim = robust_avg + CLIP_K * robust_std
    clipped = np.minimum(env, top_lim)
    lp_b = lowpass_coefficients(fs)
    lp_power = matlab_filtfilt(lp_b, power)
    lp_clipped = matlab_filtfilt(lp_b, clipped ** 2)
    avg_lp = np.nanmean(lp_clipped)
    std_lp = np.nanstd(lp_clipped, ddof=1)
    norm_power = (lp_power - avg_lp) / std_lp
    # St08:76, 84-85
    time_axis = np.arange(1, n + 1) / fs
    cand = matlab_findpeaks(norm_power, time_axis, PEAK_THRESHOLD, MIN_PEAK_DISTANCE_S)
    counts = {"candidates": int(cand.size)}
    loc = time_axis[cand]
    # Step 1
    lfp = raw - raw.mean()
    _, r_sig = robust_mean(lfp, 4.0)
    starts, stops = _local_runs(np.abs(lfp) > RAW_SIGMA_K * r_sig)
    iv_start, iv_stop = starts / fs, stops / fs
    # Step 2: keep = loc < start | loc > stop, for every interval
    keep = np.ones(cand.size, dtype=bool)
    if iv_start.size:
        k = np.searchsorted(iv_start, loc, side="right") - 1      # last interval starting at or before loc
        has = k >= 0
        keep[has] = ~((loc[has] >= iv_start[k[has]]) & (loc[has] <= iv_stop[k[has]]))
    cand, loc = cand[keep], loc[keep]
    counts["after_step2_noise"] = int(cand.size)
    counts["after_step3_reference_not_applied"] = int(cand.size)
    counts["after_step4_ied_not_applied"] = int(cand.size)
    # Step 5
    above = norm_power > BOUNDARY_THRESHOLD
    not_above_idx = np.where(~above)[0] + 1                          # 1-based samples that are not above
    li = np.minimum(np.maximum(_matlab_round(loc * fs), 1), n)
    j = np.searchsorted(not_above_idx, li, side="right") - 1         # last not-above <= li
    beg = np.where(j >= 0, not_above_idx[np.maximum(j, 0)] + 1, 1)
    j2 = np.searchsorted(not_above_idx, li, side="left")             # first not-above >= li
    fin = np.where(j2 < not_above_idx.size, not_above_idx[np.minimum(j2, not_above_idx.size - 1)], n)
    dur = (fin - beg) / fs
    keep = (dur > DUR_MIN_S) & (dur < DUR_MAX_S)
    cand, loc, beg, fin, dur = cand[keep], loc[keep], beg[keep], fin[keep], dur[keep]
    counts["after_step5_duration"] = int(cand.size)
    # QC-1
    pk = norm_power[cand]
    keep = pk <= PEAK_MAX
    cand, loc, beg, fin, dur, pk = cand[keep], loc[keep], beg[keep], fin[keep], dur[keep], pk[keep]
    counts["after_qc1_peak_le_7"] = int(cand.size)
    out = dict(peak_index=cand.astype(np.int64), peak_time_s=loc, peak_value=pk,
               beg_smp=beg, fin_smp=fin, dur_s=dur, counts=counts,
               stats=dict(robust_avg=robust_avg, robust_std=robust_std, top_lim=top_lim,
                          lp_clipped_mean=float(avg_lp), lp_clipped_std=float(std_lp),
                          raw_robust_sd=float(r_sig), n_noise_intervals=int(iv_start.size)))
    if return_signals:
        out.update(bandpassed=bp, normalized_power=norm_power)
    return out
