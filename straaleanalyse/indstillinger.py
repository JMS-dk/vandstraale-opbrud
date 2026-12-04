"""Samlede indstillinger for analysen.

Alle tal kan overskrives fra indstillingscellen i notebooken, fx
``Indstillinger(skala_px_pr_mm=83.6, roi_x=2020)``.
"""
from dataclasses import dataclass, asdict


@dataclass
class Indstillinger:
    # --- Data ---
    billedmappe: str = "data/serie"     # mappe med billedserien
    filtype: str = "jpg"                # "jpg" eller "dng"
    outputmappe: str = "output"         # her gemmes CSV og figurer
    udelad: tuple = ("kalibrering",)    # filer hvis navn indeholder en af disse tekster springes over

    # --- Skala og geometri ---
    skala_px_pr_mm: float = 83.6        # målt på kalibreringsbilledet
    roi_x: int = 2020                   # strålens omtrentlige x-position (px)
    roi_halvbredde: int = 300           # ROI = roi_x ± roi_halvbredde
    rotation: str = "auto"              # "auto" eller 0/90/180/270 (grader med uret, efter EXIF)
    dyse_y_px: float | None = None      # dysens nederste kant; None = find automatisk

    # --- Billedbehandling ---
    udglatning_sigma: float = 1.5       # let gaussisk udglatning (px)
    vindue_halvbredde: int = 50         # kanter søges i centerlinje ± denne bredde (px)
    baggrund_afstand: int = 5           # afstand fra vinduet til baggrundsbåndene (px)
    baggrund_bredde: int = 30           # bredde af hvert baggrundsbånd (px)
    kontrast_niveau: float = 0.5        # kant ved 50 % mellem baggrund og mørkeste punkt
    min_kontrast_sigma: float = 5.0     # kantens kontrast skal være > n · baggrundsstøj
    min_kontrast_abs: float = 3.0       # ... og > dette antal gråtoner
    kant_spring_px: float = 4.0         # kantpunkter der springer mere end dette fra nabolaget fjernes

    # --- Opbrud og stabil del ---
    min_hul_raekker: int = 6            # huller kortere end dette lukkes (rækker)
    max_spring_hul_px: int = 800        # længere huller (op til dette) springes over, hvis der under dem ...
    min_straale_efter_hul_px: int = 300 # ... følger mindst så mange rækker sammenhængende stråle
    min_D_andel: float = 0.2            # stråle "til stede" hvis D > andel · D_ref
    max_D_andel: float = 2.5            # ... og D < andel · D_ref
    stabil_laengde_px: int = 800        # stabil del: stykket lige over analysevinduet (px)
    R_kilde: str = "stabil"             # "stabil" (D0/2) eller "vindue" (middel-D/2 i analysevinduet)

    # --- Bølgelængde ---
    analyse_laengde_px: int = 1200      # analysevindue over z_b (px)
    analyse_margin_px: int = 25         # spring de sidste rækker lige over z_b over (selve afsnøringen)
    lambda_min_R: float = 4.0           # søg λ mellem 4·R ...
    lambda_max_R: float = 16.0          # ... og 16·R
    hals_prominens_px: float = 1.0      # mindste dybde af en hals i D(z) (px)

    # --- Kvalitetsfiltre ---
    min_halse: int = 3
    max_andel_manglende_kanter: float = 0.20
    boble_graense_sigma: float = 3.0    # boble hvis z_b < median − n · robust spredning
    boble_min_spredning_px: float = 0.0 # nedre grænse for den robuste spredning (px)

    # --- Output ---
    csv_separator: str = ","            # ";" passer til dansk Excel
    csv_decimal: str = "."              # "," passer til dansk Excel

    def som_dict(self):
        return asdict(self)
