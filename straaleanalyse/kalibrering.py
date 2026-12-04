"""Kontrol af skalaen (px/mm) ud fra linealens streger på kalibreringsbilledet.

Stregerne på linealen ligger med fast afstand (0,5 mm). En lodret profil
gennem stregerne er derfor periodisk, og perioden findes som toppen i
amplitudespektret. Skala = periode / stregafstand.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

from .billede import indlaes_graa
from .boelge import parabel_top


def maal_skala(sti, x_fra, x_til, y_fra, y_til, streg_afstand_mm=0.5,
               skala_min=50.0, skala_max=150.0, udfyld=16):
    """Mål px/mm fra linealen i rektanglet [x_fra:x_til, y_fra:y_til].

    Søgeområdet skala_min–skala_max (px/mm) skal udelukke både de hele mm
    (dobbelt periode) og overtoner (halv periode).
    Returnerer (px_pr_mm, detaljer til plot).
    """
    g = np.asarray(indlaes_graa(sti), dtype=np.float32)
    profil = g[y_fra:y_til, x_fra:x_til].mean(axis=1)
    profil = profil - gaussian_filter1d(profil, 100)        # fjern langsom variation
    n = len(profil)
    N = udfyld * int(2 ** np.ceil(np.log2(n)))
    spek = np.abs(np.fft.rfft(profil * np.hanning(n), N))
    f = np.fft.rfftfreq(N)                                  # cykler pr. px
    p_min = skala_min * streg_afstand_mm
    p_max = skala_max * streg_afstand_mm
    i_lo, i_hi = np.searchsorted(f, 1 / p_max), np.searchsorted(f, 1 / p_min)
    i = i_lo + int(np.argmax(spek[i_lo:i_hi]))
    periode = 1.0 / (parabel_top(spek, i) * (f[1] - f[0]))
    skala = periode / streg_afstand_mm
    return skala, dict(profil=profil, f=f, spektrum=spek, periode=periode,
                       omraade=(x_fra, x_til, y_fra, y_til), billede=g)


def plot_kalibrering(detaljer, skala, sti=None):
    """Vis det valgte område på linealen og spektret med den fundne top."""
    import matplotlib.pyplot as plt
    x0, x1, y0, y1 = detaljer["omraade"]
    g = detaljer["billede"]
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(14, 4.5),
                                     gridspec_kw={"width_ratios": [1, 1.6, 1.6]})
    a1.imshow(g[y0:y0 + 600, x0 - 100:x1 + 300], cmap="gray",
              extent=(x0 - 100, x1 + 300, y0 + 600, y0))
    a1.axvspan(x0, x1, color="y", alpha=0.25)
    a1.set_title("Udsnit af linealen")
    a1.set_xlabel("x [px]")
    a1.set_ylabel("y [px]")
    p = detaljer["profil"]
    a2.plot(np.arange(len(p))[:600] + y0, p[:600])
    a2.set_xlabel("y [px]")
    a2.set_ylabel("Intensitet (trend fjernet)")
    a2.set_title("Profil gennem stregerne")
    f, s = detaljer["f"], detaljer["spektrum"]
    m = (f > 1 / 200) & (f < 1 / 10)
    a3.plot(1 / f[m], s[m])
    a3.axvline(detaljer["periode"], color="r", linestyle="--",
               label=f"periode {detaljer['periode']:.2f} px → {skala:.2f} px/mm")
    a3.set_xlabel("Periode [px]")
    a3.set_ylabel("Amplitude")
    a3.set_title("Spektrum")
    a3.legend(fontsize=8)
    fig.tight_layout()
    if sti is not None:
        fig.savefig(sti, dpi=150, bbox_inches="tight")
    return fig
