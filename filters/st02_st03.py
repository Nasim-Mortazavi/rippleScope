# St02 (line-noise band-stops, every 60 Hz harmonic up to 0.48 fs) and St03 (1 Hz high-pass, then 250 Hz
# low-pass), with EEGLAB's own kernels (export_kernels.m), each applied once with the group delay removed,
# as EEGLAB firfilt does. Order as in the pipeline: all St02 band-stops in turn, then St03 high-pass, low-pass.
import os, glob, numpy as np
from scipy.signal import fftconvolve
HERE = os.path.dirname(os.path.abspath(__file__))
_K = {}
def _kernels(fs):
    key = int(round(fs))
    if key not in _K:
        st02 = [np.loadtxt(f) for f in sorted(glob.glob(os.path.join(HERE, "kernels", f"st02_fs{key}_h*.txt")))]
        if not st02:
            raise ValueError(f"no kernels for fs {fs}")
        _K[key] = st02 + [np.loadtxt(os.path.join(HERE, "kernels", f"st03_{p}_fs{key}.txt")) for p in ("hp", "lp")]
    return _K[key]
def _firfilt(b, x):
    d = (b.size - 1) // 2
    return fftconvolve(np.concatenate([np.full(d, x[0]), x, np.full(d, x[-1])]), b, mode="valid")
def preprocess(x, fs):
    for b in _kernels(fs):
        x = _firfilt(b, x)
    return x
