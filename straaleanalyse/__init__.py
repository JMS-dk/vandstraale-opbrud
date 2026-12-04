"""Billedanalyse af en lodret vandstråles opbrud (Rayleigh–Plateau-ustabilitet).

Måler pr. billede strålens radius R, opbrudspunktet z_b og bølgelængden λ ved
opbruddet, og beregner Λ = λ/R med tre metoder.
"""
from .indstillinger import Indstillinger
from .analyse import (KOLONNER, LAMBDA_GRAENSE, LAMBDA_TEORI, METODER,
                      analyser_fil, analyser_graa, analyser_serie, find_filer,
                      gem_csv, marker_bobler, statistik)

__all__ = [
    "Indstillinger", "KOLONNER", "LAMBDA_GRAENSE", "LAMBDA_TEORI", "METODER",
    "analyser_fil", "analyser_graa", "analyser_serie", "find_filer", "gem_csv",
    "marker_bobler", "statistik",
]
