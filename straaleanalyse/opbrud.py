"""Dysens nederste kant, opbrudspunktet z_b og startdiameteren D0."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import binary_closing, label

from .kanter import AnalyseFejl


@dataclass
class Forloeb:
    dyse_y: float         # dysens nederste kant (række)
    z_b: int              # opbrudspunkt: sidste række med sammenhængende stråle
    D_ref: float          # grov diameter brugt til at afgøre om strålen er til stede
    D0: float             # startdiameter i den stabile del
    til_stede: np.ndarray # pr. række: sammenhængende stråle målt
    stabil: tuple         # (fra, til) rækker for den stabile del


def referencezone(H):
    """Rækker hvor strålen altid forventes sammenhængende (10–35 % fra toppen)."""
    return slice(int(0.10 * H), int(0.35 * H))


def luk_huller(maske, n):
    """Luk huller kortere end n rækker i en 1D-maske."""
    if n <= 1:
        return maske.copy()
    polstret = np.pad(maske, n)
    return binary_closing(polstret, structure=np.ones(n, bool))[n:-n]


def sammenhaengende_forloeb(til_stede, ref, ind):
    """(første, sidste) række af strålen, der går gennem referencezonen.

    Korte huller lukkes. Et længere hul (fx fra lav kontrast) springes også
    over, hvis der under det følger et langt sammenhængende stykke stråle:
    dråber under opbruddet er korte, så det kan ikke være opbruddet.
    """
    etiketter, antal = label(luk_huller(til_stede, ind.min_hul_raekker))
    if antal == 0:
        return None
    stykker = [(int(r[0]), int(r[-1])) for r in
               (np.flatnonzero(etiketter == i) for i in range(1, antal + 1))]
    taelling = np.bincount(etiketter[ref], minlength=antal + 1)
    taelling[0] = 0
    if taelling.max() == 0:
        return None
    i = int(taelling.argmax()) - 1
    fra, til = stykker[i]
    sidst = til
    for nf, nt in stykker[i + 1:]:
        if nf - sidst > ind.max_spring_hul_px:
            break
        sidst = nt
        if nt - nf + 1 >= ind.min_straale_efter_hul_px:
            til = nt
    return fra, til


def find_forloeb(D, gyldig, ind, dyse_y=None):
    """Find den sammenhængende stråle fra dysen til opbruddet.

    Dysens position tages fra indstillingerne, ellers fra `dyse_y`, ellers fra
    toppen af det sammenhængende forløb.
    """
    H = len(D)
    ref = referencezone(H)
    D_ref = np.nanmedian(np.where(gyldig[ref], D[ref], np.nan)) if gyldig[ref].any() else np.nan
    if not np.isfinite(D_ref):
        raise AnalyseFejl("ingen stråle i referencezonen (10–35 % fra toppen)")

    til_stede = gyldig & (D > ind.min_D_andel * D_ref) & (D < ind.max_D_andel * D_ref)
    forloeb = sammenhaengende_forloeb(til_stede, ref, ind)
    if forloeb is None:
        raise AnalyseFejl("ingen sammenhængende stråle fundet")
    raekker = np.flatnonzero(til_stede[forloeb[0]:forloeb[1] + 1]) + forloeb[0]
    start, z_b = int(raekker[0]), int(raekker[-1])

    if ind.dyse_y_px is not None:
        dyse_y = float(ind.dyse_y_px)
    elif dyse_y is None:
        dyse_y = float(start)
    if z_b - dyse_y < 100:
        raise AnalyseFejl(f"for kort stråle (dyse {dyse_y:.0f}, z_b {z_b})")

    # Stabil del: lige over analysevinduet, hvor forstyrrelsen endnu er lille.
    # Strålen tyndes ud af tyngden, så R måles tæt på der hvor λ måles.
    til = int(max(dyse_y + 50, z_b - ind.analyse_laengde_px))
    fra = int(max(dyse_y, til - ind.stabil_laengde_px))
    D0 = np.nanmedian(np.where(til_stede[fra:til], D[fra:til], np.nan))
    if not np.isfinite(D0):
        raise AnalyseFejl("ingen kanter i den stabile del")
    return Forloeb(dyse_y, z_b, float(D_ref), float(D0), til_stede, (fra, til))


def andel_manglende(gyldig, fra, til):
    """Andel rækker mellem dyse og z_b hvor kanterne ikke kunne måles."""
    del_ = gyldig[int(fra):int(til) + 1]
    return float(1 - del_.mean()) if len(del_) else 1.0
