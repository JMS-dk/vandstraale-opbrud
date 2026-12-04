"""Bølgelængden λ ved opbruddet, bestemt med tre metoder.

* halse:      medianafstanden mellem naboindsnævringer (minima i D(z))
* autokorr:   første tydelige top i autokorrelationen af D(z)
* fft:        største top i amplitudespektret af D(z)
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks


def parabel_top(y, i):
    """Sub-sample-placering af en top i y[i] ved parabeltilpasning."""
    if i <= 0 or i >= len(y) - 1:
        return float(i)
    a, b, c = y[i - 1], y[i], y[i + 1]
    naevner = a - 2 * b + c
    return float(i) if naevner == 0 else i + 0.5 * (a - c) / naevner


def forbered_signal(D, fra, til, glat=2.0):
    """Udtag D(z) i analysevinduet, udfyld huller, fjern trend og glat let.

    Returnerer (rå D i vinduet, afvigelse fra trend).
    """
    seg = np.asarray(D[fra:til], dtype=float)
    ok = np.isfinite(seg)
    if ok.sum() < 0.7 * len(seg) or len(seg) < 50:
        raise ValueError("for få kanter i analysevinduet")
    z = np.arange(len(seg))
    seg = np.interp(z, z[ok], seg[ok])
    trend = np.polyval(np.polyfit(z, seg, 2), z)
    return seg, gaussian_filter1d(seg - trend, glat)


def find_halse(d, lam_gaet, prominens):
    """Indsnævringer = lokale minima i den trendfjernede diameter."""
    afstand = max(5, int(0.6 * lam_gaet)) if np.isfinite(lam_gaet) else 20
    idx, _ = find_peaks(-d, distance=afstand, prominence=prominens)
    return idx


def lambda_halse(halse):
    """Medianafstand mellem naboindsnævringer (px)."""
    return float(np.median(np.diff(halse))) if len(halse) >= 2 else np.nan


def lambda_autokorr(d, lam_min, lam_max):
    """Bølgelængde fra den højeste top i autokorrelationen inden for [lam_min, lam_max]."""
    n = len(d)
    d = d - d.mean()
    spek = np.fft.rfft(d, 2 * n)
    ak = np.fft.irfft(np.abs(spek) ** 2)[:n]
    ak = ak / (n - np.arange(n))            # middelret (unbiased)
    ak = ak / ak[0]
    lo, hi = max(2, int(lam_min)), min(int(lam_max) + 1, n - 2)
    if hi <= lo:
        return np.nan
    toppe, _ = find_peaks(ak[lo:hi])
    if len(toppe) == 0:
        return np.nan
    i = lo + toppe[np.argmax(ak[lo + toppe])]
    return parabel_top(ak, i)


def lambda_fft(d, lam_min, lam_max, udfyld=16):
    """Bølgelængde fra den største top i amplitudespektret (Hann-vindue, nulpolstret)."""
    n = len(d)
    N = udfyld * int(2 ** np.ceil(np.log2(n)))
    spek = np.abs(np.fft.rfft((d - d.mean()) * np.hanning(n), N))
    f = np.fft.rfftfreq(N)
    i_lo = np.searchsorted(f, 1.0 / lam_max)
    i_hi = np.searchsorted(f, 1.0 / lam_min)
    if i_hi - i_lo < 3:
        return np.nan
    i = i_lo + int(np.argmax(spek[i_lo:i_hi]))
    if i in (i_lo, i_hi - 1):               # top på kanten af søgeområdet = ingen rigtig top
        return np.nan
    fi = parabel_top(spek, i) * (f[1] - f[0])
    return 1.0 / fi if fi > 0 else np.nan


def maal_boelgelaengde(D, fra, til, R, ind):
    """Kør alle tre metoder. Returnerer dict med λ'er, halse og signal."""
    seg, d = forbered_signal(D, fra, til)
    lam_min, lam_max = ind.lambda_min_R * R, ind.lambda_max_R * R
    lam_ak = lambda_autokorr(d, lam_min, lam_max)
    lam_fft = lambda_fft(d, lam_min, lam_max)
    gaet = next((v for v in (lam_ak, lam_fft) if np.isfinite(v)), 9.0 * R)
    halse = find_halse(d, gaet, ind.hals_prominens_px)
    return {
        "lambda_halse": lambda_halse(halse),
        "lambda_autokorr": lam_ak,
        "lambda_fft": lam_fft,
        "halse": fra + halse,
        "D_vindue": seg,
        "d_vindue": d,
    }
