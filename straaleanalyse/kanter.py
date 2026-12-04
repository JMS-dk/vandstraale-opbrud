"""Strålens centerlinje, baggrund pr. række og venstre/højre kant."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, median_filter, uniform_filter1d
from scipy.stats import theilslopes


class AnalyseFejl(Exception):
    """Billedet kan ikke analyseres (fx ingen stråle fundet)."""


@dataclass
class Kanter:
    c: np.ndarray         # centerlinje pr. række (ROI-koordinater)
    xl: np.ndarray        # venstre kant pr. række (NaN = ingen kant)
    xr: np.ndarray        # højre kant pr. række
    D: np.ndarray         # diameter xr − xl (px)
    gyldig: np.ndarray    # begge kanter fundet
    bg_v: np.ndarray      # baggrundsniveau venstre/højre
    bg_h: np.ndarray
    stoej: np.ndarray     # baggrundsstøj pr. række


def find_centerlinje(g, min_punkter=20):
    """Tilpas en ret linje x = a·y + b gennem strålen (robust Theil–Sen-fit)."""
    gs = gaussian_filter(g, (8, 10))
    lokal = gs - uniform_filter1d(gs, 201, axis=1, mode="nearest")
    ys = np.arange(0, g.shape[0], 8)
    raekker = lokal[ys]
    xs = raekker.argmin(axis=1).astype(float)
    dybde = -raekker.min(axis=1)
    median = np.median(raekker, axis=1, keepdims=True)
    stoej = 1.4826 * np.median(np.abs(raekker - median), axis=1)
    brug = dybde > 5 * np.maximum(stoej, 1e-3)
    if brug.sum() < min_punkter:
        raise AnalyseFejl("kunne ikke finde strålen i ROI")
    a, b = theilslopes(xs[brug], ys[brug])[:2]
    # Fit igen kun med punkter tæt på linjen (fjerner dyse, arm og dråber)
    taet = brug & (np.abs(xs - (a * ys + b)) < 30)
    if taet.sum() >= min_punkter:
        a, b = np.polyfit(ys[taet], xs[taet], 1)
    return float(a), float(b)


def udtag_baand(g, xstart, bredde):
    """Udtag pr. række et vandret bånd [xstart, xstart+bredde) (klippes ved kanten)."""
    raekker = np.arange(g.shape[0])[:, None]
    idx = np.clip(xstart[:, None] + np.arange(bredde), 0, g.shape[1] - 1)
    return g[raekker, idx]


def niveau_og_stoej(baand, glat=31):
    """Baggrundsniveau (median) og støj (MAD) pr. række, glattet langs strålen."""
    niveau = np.median(baand, axis=1)
    stoej = 1.4826 * np.median(np.abs(baand - niveau[:, None]), axis=1)
    return (median_filter(niveau, glat, mode="nearest"),
            median_filter(stoej, glat, mode="nearest"))


def ydre_kant(v, bg, stoej, ind, rand_bredde=20):
    """Find strålens ydre kant set fra venstre i hvert rækkeudsnit `v`.

    Søgningen går udefra og ind: første sted hvor to pixels i træk er tydeligt
    mørkere end baggrunden, er strålens rand. Randens mørkeste punkt findes
    inden for `rand_bredde` px derfra, og kanten ligger hvor intensiteten
    krydser bg − niveau·(bg − min), søgt udad fra det mørkeste punkt.
    Kun centerlinjen placerer vinduet; kanten afhænger ikke af den, og de to
    kanter kan være forskelligt mørke. Lav kontrast i forhold til støjen giver NaN.
    """
    n, m = v.shape
    r = np.arange(n)
    kol = np.arange(m)
    graense = np.maximum(ind.min_kontrast_sigma * stoej, ind.min_kontrast_abs)
    moerk = v < (bg - graense)[:, None]
    moerk2 = moerk[:, :-1] & moerk[:, 1:]
    fundet = moerk2.any(axis=1)
    i_ind = moerk2.argmax(axis=1)
    i_rand = (kol[None, :] >= i_ind[:, None]) & (kol[None, :] < i_ind[:, None] + rand_bredde)
    i_min = np.where(i_rand, v, np.inf).argmin(axis=1)
    kontrast = bg - v[r, i_min]
    taerskel = bg - ind.kontrast_niveau * kontrast
    over = (v >= taerskel[:, None]) & (kol[None, :] < i_min[:, None])
    j = np.where(over, kol[None, :], -1).max(axis=1)
    ok = fundet & (j >= 0)
    jj = np.clip(j, 0, m - 2)
    v0, v1 = v[r, jj], v[r, jj + 1]
    x = jj + (v0 - taerskel) / np.maximum(v0 - v1, 1e-6)
    return np.where(ok, x, np.nan)


def fjern_spring(x, max_spring, glat=31):
    """Fjern korte spring i en kantkurve (fx en mørk plet i baggrunden).

    Punkter der afviger mere end `max_spring` px (eller 4 gange kantens egen
    robuste spredning, hvis den er større) fra en løbende median over `glat`
    rækker sættes til NaN. Strålens egne bølger er langt bredere.
    """
    ok = np.isfinite(x)
    if ok.sum() < glat:
        return x
    ys = np.arange(len(x))
    ref = median_filter(np.interp(ys, ys[ok], x[ok]), glat, mode="nearest")
    afv = np.abs(x - ref)
    graense = max(max_spring, 4 * 1.4826 * np.nanmedian(afv))
    return np.where(afv <= graense, x, np.nan)


def kant_fra_midten(v, bg, stoej, ind):
    """Kant set fra venstre i en halv vinduesbredde: fra det mørkeste punkt og udad.

    Robust over for mørke pletter i baggrunden, men kræver at centerlinjen
    ligger mellem strålens to kanter.
    """
    n, m = v.shape
    r = np.arange(n)
    kol = np.arange(m)
    i_min = v.argmin(axis=1)
    kontrast = bg - v[r, i_min]
    taerskel = bg - ind.kontrast_niveau * kontrast
    over = (v >= taerskel[:, None]) & (kol[None, :] < i_min[:, None])
    j = np.where(over, kol[None, :], -1).max(axis=1)
    ok = (j >= 0) & (kontrast > np.maximum(ind.min_kontrast_sigma * stoej, ind.min_kontrast_abs))
    jj = np.clip(j, 0, m - 2)
    v0, v1 = v[r, jj], v[r, jj + 1]
    x = jj + (v0 - taerskel) / np.maximum(v0 - v1, 1e-6)
    return np.where(ok, x, np.nan)


def vaelg_kant(a, b, enig=2.0, glat=61, max_afv=6.0):
    """Kombinér to kantestimater række for række.

    Hvor de er enige (inden for `enig` px), bruges middelværdien. Ellers vælges
    det estimat, der ligger tættest på kantens forløb i nabolaget (løbende
    median af de enige rækker), hvis det ligger inden for `max_afv` px.
    """
    ys = np.arange(len(a))
    begge = np.isfinite(a) & np.isfinite(b) & (np.abs(a - b) <= enig)
    if begge.sum() < 0.2 * len(a):
        return a
    ref = median_filter(np.interp(ys, ys[begge], (0.5 * (a + b))[begge]), glat, mode="nearest")
    da = np.where(np.isfinite(a), np.abs(a - ref), np.inf)
    db = np.where(np.isfinite(b), np.abs(b - ref), np.inf)
    valgt = np.where(da <= db, a, b)
    x = np.where(np.minimum(da, db) <= max_afv, valgt, np.nan)
    return np.where(begge, 0.5 * (a + b), x)


def kanter_i_vindue(vindue, bg_v, st_v, bg_h, st_h, ind, kombiner=True):
    """Venstre og højre kant (vindueskoordinater).

    Hver kant findes på to måder (udefra og ind, og fra midten og ud), og
    estimaterne kombineres, så hverken en skæv centerlinje eller mørke
    pletter i baggrunden ødelægger målingen.
    """
    m = vindue.shape[1]
    W = (m - 1) // 2
    xl = ydre_kant(vindue, bg_v, st_v, ind)
    xr = (m - 1) - ydre_kant(vindue[:, ::-1], bg_h, st_h, ind)
    if not kombiner:
        return xl, xr
    xl_m = kant_fra_midten(vindue[:, :W + 1], bg_v, st_v, ind)
    xr_m = (m - 1) - kant_fra_midten(vindue[:, W:][:, ::-1], bg_h, st_h, ind)
    return vaelg_kant(xl, xl_m), vaelg_kant(xr, xr_m)


def foelg_centerlinje(g, a, b, W, glat=201):
    """Følg strålens svage krumning ud fra den rette linje.

    I et bånd på ±2W om linjen findes pr. række de yderste mørke pixels; midten
    imellem dem er uafhængig af, at de to kanter kan være forskelligt mørke.
    Resultatet glattes kraftigt langs strålen, og rækker uden mørke interpoleres.
    Uden nok data bruges den rette linje.
    """
    ys = np.arange(g.shape[0])
    linje = a * ys + b
    x0 = np.rint(linje).astype(int) - 2 * W
    baand = udtag_baand(g, x0, 4 * W + 1)
    niveau = np.median(baand, axis=1, keepdims=True)
    stoej = 1.4826 * np.median(np.abs(baand - niveau), axis=1, keepdims=True)
    moerk = baand < niveau - np.maximum(4 * stoej, 2.5)
    ok = moerk.sum(axis=1) >= 3
    if ok.sum() < 0.2 * len(ys):
        return linje
    kol = np.arange(4 * W + 1)
    venstre = np.where(moerk, kol, 4 * W).min(axis=1)
    hoejre = np.where(moerk, kol, 0).max(axis=1)
    c = x0 + 0.5 * (venstre + hoejre)
    c = np.interp(ys, ys[ok], c[ok])
    c = median_filter(c, glat, mode="nearest")
    return gaussian_filter1d(c, glat / 4, mode="nearest")


def tilpas_centerlinje(k, til, glat=401, min_raekker=200):
    """Glat centerlinje fra midtpunkterne af rækker med to tydelige kanter.

    Rækker over `til` (opbruddet) hvis diameter ligger tæt på medianen bruges.
    Midtpunkterne glattes med en løbende median og et gaussisk filter, så
    strålens svage krumning følges. Returnerer None ved for få data.
    """
    ys = np.arange(len(k.D))
    D_med = np.nanmedian(k.D[:int(til)])
    brug = (ys <= til) & k.gyldig & (np.abs(k.D - D_med) < 0.25 * D_med)
    if brug.sum() < min_raekker:
        return None
    c = np.interp(ys, ys[brug], 0.5 * (k.xl + k.xr)[brug])
    c = median_filter(c, glat, mode="nearest")
    return gaussian_filter1d(c, glat / 4, mode="nearest")


def blok_diameter(g, c, ind, blok=40):
    """Diameter målt på blokke af `blok` rækker, midlet langs den rettede stråle.

    Midlingen sænker støjen, så den svage stråle øverst i billedet kan følges.
    Returnerer (blokkenes første række, D pr. blok med NaN hvor ingen kant).
    """
    W, afst, bred = ind.vindue_halvbredde, ind.baggrund_afstand, ind.baggrund_bredde
    halv = W + afst + bred
    rettet = udtag_baand(g, np.rint(c).astype(int) - halv, 2 * halv + 1)
    n = len(c) // blok
    blokke = rettet[:n * blok].reshape(n, blok, -1).mean(axis=1)
    vindue = blokke[:, bred + afst:bred + afst + 2 * W + 1]
    bg_v, st_v = niveau_og_stoej(blokke[:, :bred], glat=1)
    bg_h, st_h = niveau_og_stoej(blokke[:, -bred:], glat=1)
    xl, xr = kanter_i_vindue(vindue, bg_v, st_v, bg_h, st_h, ind, kombiner=False)
    return np.arange(n) * blok, xr - xl


def find_dyse(g, c, ind, D_ref, start_y, blok=40, max_huller=2):
    """Dysens nederste kant: hvor strålen ikke længere kan følges opad.

    Fra `start_y` (et sted med sikker stråle) gås blokvis opad, så længe
    blokkens diameter ligner strålens (0,6–1,6 · D_ref). Op til `max_huller`
    blokke i træk uden stråle accepteres.
    """
    y0, Db = blok_diameter(g, c, ind, blok)
    straale = np.isfinite(Db) & (Db > 0.6 * D_ref) & (Db < 1.6 * D_ref)
    i = min(int(start_y) // blok, len(Db) - 1)
    oeverst, huller = i, 0
    while i > 0:
        i -= 1
        if straale[i]:
            oeverst, huller = i, 0
        else:
            huller += 1
            if huller > max_huller:
                break
    return float(y0[oeverst])


def maal_kanter(g, c, ind):
    """Mål venstre og højre kant hver for sig i vinduet om centerlinjen c(y)."""
    W = ind.vindue_halvbredde
    x0 = np.rint(c).astype(int) - W
    vindue = udtag_baand(g, x0, 2 * W + 1)

    # Baggrund på hver side for sig: kanterne kan være forskelligt mørke
    afst, bred = ind.baggrund_afstand, ind.baggrund_bredde
    bg_v, st_v = niveau_og_stoej(udtag_baand(g, x0 - afst - bred, bred))
    bg_h, st_h = niveau_og_stoej(udtag_baand(g, x0 + 2 * W + 1 + afst, bred))

    xl, xr = kanter_i_vindue(vindue, bg_v, st_v, bg_h, st_h, ind)
    xl_abs = fjern_spring(x0 + xl, ind.kant_spring_px)
    xr_abs = fjern_spring(x0 + xr, ind.kant_spring_px)
    D = xr_abs - xl_abs
    gyldig = np.isfinite(D) & (D > 1)
    D = np.where(gyldig, D, np.nan)
    return Kanter(c, xl_abs, xr_abs, D, gyldig, bg_v, bg_h, np.maximum(st_v, st_h))
