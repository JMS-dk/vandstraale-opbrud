"""Analyse af ét billede og af en hel serie."""
from pathlib import Path

import numpy as np
import pandas as pd

from .billede import forbehandl, indlaes_graa, orienter, udtag_roi
from .boelge import maal_boelgelaengde
from .kanter import (AnalyseFejl, find_centerlinje, find_dyse, foelg_centerlinje,
                     maal_kanter, tilpas_centerlinje)
from .opbrud import andel_manglende, find_forloeb

METODER = ("halse", "autokorr", "fft")
LAMBDA_TEORI = 9.01          # hurtigst voksende forstyrrelse (Rayleigh)
LAMBDA_GRAENSE = 2 * np.pi   # grænse for ustabilitet

KOLONNER = (
    ["nr", "fil", "rotation", "dyse_y_px", "z_b_px", "z_b_mm",
     "R_px", "R_mm", "R_stabil_px", "R_vindue_px"]
    + [f"lambda_{m}_px" for m in METODER]
    + [f"lambda_{m}_mm" for m in METODER]
    + [f"Lambda_{m}" for m in METODER]
    + ["antal_halse", "andel_manglende_kanter", "ok", "boble", "aarsag"]
)


def tom_raekke(navn="", nr=0):
    """Resultatrække med NaN, så fejlbilleder stadig får en række i CSV'en."""
    r = {k: np.nan for k in KOLONNER}
    r.update(nr=nr, fil=navn, ok=False, boble=False, aarsag="", antal_halse=0)
    return r


def analyser_graa(g, ind, navn="", nr=0, diagnose=False):
    """Analysér et gråtonebillede (allerede indlæst). Kaster ikke fejl videre.

    Returnerer (resultatrække, diagnosedata eller None).
    """
    r = tom_raekke(navn, nr)
    diag = None
    try:
        r, diag = _analyser(g, ind, r, diagnose)
    except Exception as e:  # ét dårligt billede må ikke stoppe serien
        r["aarsag"] = f"fejl: {type(e).__name__}: {e}"
    return r, diag


def analyser_fil(sti, ind, nr=0, diagnose=False):
    """Indlæs og analysér én billedfil. Fejl returneres i 'aarsag'."""
    sti = Path(sti)
    try:
        g = indlaes_graa(sti)
    except Exception as e:
        r = tom_raekke(sti.name, nr)
        r["aarsag"] = f"fejl ved indlæsning: {type(e).__name__}: {e}"
        return r, None
    return analyser_graa(g, ind, sti.name, nr, diagnose)


def _analyser(g, ind, r, diagnose):
    """Selve analysen: rotation → ROI → kanter → opbrud → R → λ → Λ."""
    g, rot = orienter(g, ind)
    roi, x_forskyd = udtag_roi(g, ind)
    del g
    gs = forbehandl(roi, ind)
    k, f = find_kanter_og_forloeb(gs, ind)

    # Analysevindue lige over opbruddet
    fra = int(max(f.dyse_y, f.z_b - ind.analyse_laengde_px))
    til = int(f.z_b - ind.analyse_margin_px)
    R_stabil = f.D0 / 2
    R_vindue = np.nanmean(k.D[fra:til]) / 2
    R = R_stabil if ind.R_kilde == "stabil" else R_vindue

    s = ind.skala_px_pr_mm
    r.update(rotation=rot, dyse_y_px=f.dyse_y, z_b_px=f.z_b,
             z_b_mm=(f.z_b - f.dyse_y) / s, R_px=R, R_mm=R / s,
             R_stabil_px=R_stabil, R_vindue_px=R_vindue,
             andel_manglende_kanter=andel_manglende(k.gyldig, f.dyse_y, f.z_b))

    b_res = maal_boelgelaengde(k.D, fra, til, R, ind)
    for m in METODER:
        lam = b_res[f"lambda_{m}"]
        r[f"lambda_{m}_px"] = lam
        r[f"lambda_{m}_mm"] = lam / s
        r[f"Lambda_{m}"] = lam / R
    r["antal_halse"] = len(b_res["halse"])
    vurder_billede(r, ind)

    diag = None
    if diagnose:
        diag = dict(roi=roi, x_forskyd=x_forskyd, kanter=k, forloeb=f,
                    vindue=(fra, til), boelge=b_res, R=R)
    return r, diag


def find_kanter_og_forloeb(gs, ind):
    """Ret linje → grove kanter → centerlinje fra kanternes midtpunkter (2 gange)."""
    a, b = find_centerlinje(gs)
    c = foelg_centerlinje(gs, a, b, ind.vindue_halvbredde)
    k = maal_kanter(gs, c, ind)
    f = find_forloeb(k.D, k.gyldig, ind)
    for _ in range(2):
        c2 = tilpas_centerlinje(k, f.z_b)
        if c2 is None:
            break
        k2 = maal_kanter(gs, c2, ind)
        try:
            f = find_forloeb(k2.D, k2.gyldig, ind)
        except AnalyseFejl:
            break
        k = k2
    if ind.dyse_y_px is None:
        dyse = find_dyse(gs, k.c, ind, f.D_ref, start_y=f.dyse_y + 50)
        f = find_forloeb(k.D, k.gyldig, ind, dyse_y=dyse)
    return k, f


def vurder_billede(r, ind):
    """Sæt 'ok' og 'aarsag' ud fra kvalitetsfiltrene for ét billede."""
    grunde = []
    if r["antal_halse"] < ind.min_halse:
        grunde.append(f"for få halse ({r['antal_halse']} < {ind.min_halse})")
    if r["andel_manglende_kanter"] > ind.max_andel_manglende_kanter:
        grunde.append(f"for mange manglende kanter ({100 * r['andel_manglende_kanter']:.0f} %)")
    if not all(np.isfinite(r[f"Lambda_{m}"]) for m in METODER):
        grunde.append("bølgelængde ikke fundet med alle metoder")
    r["ok"] = not grunde
    r["aarsag"] = "; ".join(grunde)


def marker_bobler(df, ind):
    """Markér billeder med tidligt opbrud (luftbobler) ud fra z_b i hele serien.

    Boble hvis z_b ligger mere end n robuste spredninger (1,4826·MAD) under medianen.
    Returnerer (median, grænse) i px.
    """
    z = df["z_b_px"].astype(float)
    gyldig = z.notna()
    if gyldig.sum() < 3:
        return np.nan, np.nan
    med = z[gyldig].median()
    spredning = max(1.4826 * (z[gyldig] - med).abs().median(), ind.boble_min_spredning_px)
    graense = med - ind.boble_graense_sigma * spredning
    boble = gyldig & (z < graense)
    df["boble"] = boble
    for i in df.index[boble]:
        tekst = f"boble (z_b {z[i]:.0f} px < grænse {graense:.0f} px)"
        df.at[i, "aarsag"] = "; ".join(t for t in (df.at[i, "aarsag"], tekst) if t)
        df.at[i, "ok"] = False
    return med, graense


def brug_seriens_dyse(df, ind):
    """Dysen flytter sig ikke i en serie: brug medianen af de automatisk fundne
    positioner for alle billeder og regn z_b i mm fra den. Returnerer medianen."""
    if ind.dyse_y_px is not None or df["dyse_y_px"].notna().sum() == 0:
        return np.nan
    dyse = float(df["dyse_y_px"].median())
    df["dyse_y_px"] = np.where(df["dyse_y_px"].notna(), dyse, np.nan)
    df["z_b_mm"] = (df["z_b_px"] - dyse) / ind.skala_px_pr_mm
    return dyse


def gem_csv(df, sti, ind, tilfoej=False):
    """Gem resultater som CSV (UTF-8 med BOM, så Excel viser æøå)."""
    df.to_csv(sti, mode="a" if tilfoej else "w", header=not tilfoej, index=False,
              sep=ind.csv_separator, decimal=ind.csv_decimal,
              encoding="utf-8" if tilfoej else "utf-8-sig")


def find_filer(ind):
    """Alle billeder af den valgte filtype i billedmappen, sorteret efter navn."""
    endelser = {"jpg": (".jpg", ".jpeg"), "dng": (".dng",)}.get(
        ind.filtype.lower(), (f".{ind.filtype.lower()}",))
    mappe = Path(ind.billedmappe)
    udelad = [u.lower() for u in ind.udelad]
    return sorted(p for p in mappe.iterdir()
                  if p.suffix.lower() in endelser and not any(u in p.name.lower() for u in udelad))


def analyser_serie(filer, ind, csv_sti, fremskridt=True):
    """Analysér alle filer. CSV'en skrives løbende og til sidst med bobler markeret."""
    from tqdm.auto import tqdm
    csv_sti = Path(csv_sti)
    csv_sti.parent.mkdir(parents=True, exist_ok=True)
    raekker = []
    for nr, sti in enumerate(tqdm(filer, desc="Billeder", disable=not fremskridt), start=1):
        r, _ = analyser_fil(sti, ind, nr=nr)
        raekker.append(r)
        gem_csv(pd.DataFrame([r], columns=KOLONNER), csv_sti, ind, tilfoej=nr > 1)
    df = pd.DataFrame(raekker, columns=KOLONNER)
    brug_seriens_dyse(df, ind)
    marker_bobler(df, ind)
    gem_csv(df, csv_sti, ind)
    return df


def statistik(df, ind):
    """n, middel, standardafvigelse og s/√n for Λ og R (kun ok-billeder)."""
    ok = df[df["ok"].astype(bool)]
    s = ind.skala_px_pr_mm
    stoerrelser = {f"Λ ({m})": ok[f"Lambda_{m}"] for m in METODER}
    stoerrelser["R [px]"] = ok["R_px"]
    stoerrelser["R [mm]"] = ok["R_px"] / s
    rk = []
    for navn, v in stoerrelser.items():
        v = v.astype(float).dropna()
        n = len(v)
        middel = v.mean() if n else np.nan
        std = v.std(ddof=1) if n > 1 else np.nan
        rk.append({
            "størrelse": navn, "n": n, "middel": middel, "std": std,
            "s/√n": std / np.sqrt(n) if n > 1 else np.nan,
            "afvigelse fra 9,01 [%]": (100 * (middel - LAMBDA_TEORI) / LAMBDA_TEORI
                                        if navn.startswith("Λ") else np.nan),
        })
    return pd.DataFrame(rk)
