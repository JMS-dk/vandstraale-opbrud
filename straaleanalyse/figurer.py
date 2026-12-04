"""Figurer med danske aksetitler, gemt som PNG."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .analyse import LAMBDA_GRAENSE, LAMBDA_TEORI, METODER

METODE_NAVN = {"halse": "Halse", "autokorr": "Autokorrelation", "fft": "FFT"}


def _gem(fig, sti):
    if sti is not None:
        Path(sti).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(sti, dpi=150, bbox_inches="tight")
    return fig


def histogram_Lambda(df, sti=None):
    """Histogram over Λ for hver metode med linjer ved 9,01 og 2π."""
    ok = df[df["ok"].astype(bool)]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    vaerdier = [ok[f"Lambda_{m}"].dropna().to_numpy(float) for m in METODER]
    alle = np.concatenate(vaerdier + [np.array([LAMBDA_GRAENSE, LAMBDA_TEORI])])
    bins = np.linspace(alle.min() - 0.5, alle.max() + 0.5, 30)
    for m, v in zip(METODER, vaerdier):
        ax.hist(v, bins=bins, histtype="step", linewidth=1.8,
                label=f"{METODE_NAVN[m]} (n = {len(v)})")
    ax.axvline(LAMBDA_TEORI, color="k", linestyle="--", label="9,01 (hurtigst voksende)")
    ax.axvline(LAMBDA_GRAENSE, color="r", linestyle=":", label="2π (ustabilitetsgrænse)")
    ax.set_xlabel("Λ = λ / R")
    ax.set_ylabel("Antal billeder")
    ax.set_title("Fordeling af Λ")
    ax.legend(fontsize=8)
    return _gem(fig, sti)


def z_b_over_serie(df, skala, sti=None, median=None, graense=None):
    """z_b (mm fra dysen) over billednummer; bobler markeret."""
    fig, ax = plt.subplots(figsize=(9, 4))
    z = df["z_b_mm"].astype(float)
    ok = df["ok"].astype(bool)
    boble = df["boble"].astype(bool)
    ax.plot(df["nr"], z, color="0.75", linewidth=0.8, zorder=1)
    ax.scatter(df["nr"][ok], z[ok], s=14, label="ok", zorder=2)
    ax.scatter(df["nr"][~ok & ~boble], z[~ok & ~boble], s=14, color="0.5",
               marker="s", label="frasorteret (andet)", zorder=2)
    ax.scatter(df["nr"][boble], z[boble], s=50, color="r", marker="x",
               label="boble (tidligt opbrud)", zorder=3)
    dyse = df["dyse_y_px"].astype(float)
    if graense is not None and np.isfinite(graense):
        ax.axhline((graense - np.nanmedian(dyse)) / skala, color="r", linestyle=":",
                   linewidth=1, label="boblegrænse")
    ax.set_xlabel("Billednummer")
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_ylabel("Opbrudspunkt z_b fra dysen [mm]")
    sek = ax.secondary_yaxis("right", functions=(lambda mm: mm * skala, lambda px: px / skala))
    sek.set_ylabel("z_b fra dysen [px]")
    ax.set_title("Opbrudspunkt over serien")
    ax.legend(fontsize=8)
    return _gem(fig, sti)


def diagnose(diag, r, sti=None, halvbredde=120):
    """Diagnoseplot for ét billede: kanter, dyse, z_b, analysevindue og 2R(z)."""
    roi, k, f = diag["roi"], diag["kanter"], diag["forloeb"]
    fra, til = diag["vindue"]
    b = diag["boelge"]
    ys = np.arange(roi.shape[0])
    cx = int(np.nanmedian(k.c))
    x0 = max(0, cx - halvbredde)
    udsnit = roi[:, x0:cx + halvbredde]
    lo, hi = np.percentile(udsnit, [1, 99.5])

    fig, akser = plt.subplots(1, 3, figsize=(15, 10), gridspec_kw={"width_ratios": [1, 1.4, 2]})

    # 1) Hele strålen
    ax = akser[0]
    ax.imshow(udsnit, cmap="gray", vmin=lo, vmax=hi, aspect="auto",
              extent=(x0, x0 + udsnit.shape[1], roi.shape[0], 0))
    ax.plot(k.c, ys, color="y", linewidth=0.6, label="centerlinje")
    _vandrette_linjer(ax, f, fra, til)
    ax.set_xlabel("x i ROI [px]")
    ax.set_ylabel("y fra billedets top [px]")
    ax.set_title("Hele strålen")
    ax.legend(fontsize=7, loc="lower left")

    # 2) Zoom på analysevinduet med kanter og halse
    ax = akser[1]
    y0, y1 = max(0, fra - 150), min(roi.shape[0], f.z_b + 250)
    zoom = roi[y0:y1, x0:cx + halvbredde]
    ax.imshow(zoom, cmap="gray", vmin=lo, vmax=hi, aspect="auto",
              extent=(x0, x0 + zoom.shape[1], y1, y0))
    s = slice(y0, y1)
    ax.plot(k.xl[s], ys[s], color="c", linewidth=0.8, label="venstre kant")
    ax.plot(k.xr[s], ys[s], color="m", linewidth=0.8, label="højre kant")
    for h in b["halse"]:
        ax.axhline(h, color="lime", linewidth=0.6)
    _vandrette_linjer(ax, f, fra, til)
    ax.set_ylim(y1, y0)
    ax.set_xlabel("x i ROI [px]")
    ax.set_title("Analysevindue (grøn = halse)")
    ax.legend(fontsize=7, loc="lower left")

    # 3) 2R(z) = D(z)
    ax = akser[2]
    ax.plot(k.D, ys, color="0.6", linewidth=0.6, label="2R(z) = D(z)")
    ax.plot(k.D[fra:til], ys[fra:til], color="C0", linewidth=1.0, label="analysevindue")
    ax.axvline(f.D0, color="C1", linestyle="--", label=f"D₀ = {f.D0:.1f} px")
    ax.axhspan(*f.stabil, color="C1", alpha=0.12, label="stabil del")
    halse = np.asarray(b["halse"], int)
    ax.plot(k.D[halse], halse, "o", color="lime", markeredgecolor="k", label="halse")
    _vandrette_linjer(ax, f, fra, til)
    ax.set_ylim(roi.shape[0], 0)
    ax.set_xlim(0, 2.5 * f.D0)
    ax.set_xlabel("Diameter 2R [px]")
    ax.set_ylabel("y fra billedets top [px]")
    tekst = (f"R = {r['R_px']:.2f} px ({r['R_mm']:.3f} mm)\n"
             f"z_b = {r['z_b_px']:.0f} px ({r['z_b_mm']:.1f} mm fra dysen)\n"
             + "\n".join(f"Λ {METODE_NAVN[m]}: {r[f'Lambda_{m}']:.2f}" for m in METODER))
    ax.text(0.98, 0.02, tekst, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=9, bbox=dict(facecolor="white", alpha=0.85))
    ax.set_title("Diameter langs strålen")
    ax.legend(fontsize=7, loc="upper right")

    fig.suptitle(f"Diagnose: {r['fil']}")
    fig.tight_layout()
    return _gem(fig, sti)


def _vandrette_linjer(ax, f, fra, til):
    ax.axhline(f.dyse_y, color="orange", linewidth=1, label="dyse")
    ax.axhline(f.z_b, color="r", linewidth=1, label="z_b")
    ax.axhspan(fra, til, color="C0", alpha=0.12, label="analysevindue")
