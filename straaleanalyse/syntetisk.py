"""Kunstige billeder af en vandstråle med kendt R, λ og z_b (til validering).

Strålen tegnes som en mørk silhuet med lys midte på en ujævn, støjende
baggrund. Radius r(z) = R·(1 − A(z)·cos(2π(z − z_b)/λ)), hvor amplituden A
vokser eksponentielt op mod opbruddet, så der er en hals netop ved z_b.
Under z_b tegnes dråber med samme volumen som én bølgelængde stråle.
"""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, zoom


@dataclass
class SyntetiskStraale:
    R: float = 24.0             # radius (px)
    lam: float = 216.0          # bølgelængde (px)
    z_b: int = 5000             # opbrudspunkt (px fra toppen)
    dyse_y: int = 450           # dysens nederste kant (px)
    hoejde: int = 8160
    bredde: int = 4592
    x_c: float = 2020           # strålens x ved dysen
    haeldning: float = 0.005    # px sidelæns pr. px nedad
    A_slut: float = 0.85        # forstyrrelsens amplitude ved z_b (relativ)
    vaekst_bolger: float = 1.2  # e-folderingslængde i bølgelængder
    baggrund: float = 60.0
    gradient: float = 40.0      # baggrunden bliver lysere nedad
    skyer: float = 6.0          # ujævnhed i baggrunden (gråtoner)
    stoej: float = 2.5          # pixelstøj (gråtoner)
    kontrast_v: float = 35.0    # venstre kants mørke (gråtoner)
    kontrast_h: float = 22.0    # højre kants mørke (forskellig fra venstre)
    lys_midte: float = 0.55     # midten er lysere: andel af kontrasten der fjernes
    sloering: float = 1.2       # optisk sløring (px)
    seed: int = 0


def radius_profil(s, y):
    """Strålens radius r(y); 0 under opbruddet og over dysen."""
    z = y - s.z_b
    A = s.A_slut * np.exp(z / (s.vaekst_bolger * s.lam))
    r = s.R * (1 - A * np.cos(2 * np.pi * z / s.lam))
    r[(y > s.z_b) | (y < s.dyse_y)] = 0.0
    return r


def draabe_profil(s, y):
    """Halv bredde af dråberne under opbruddet (kugler med volumen πR²λ)."""
    r_d = (0.75 * s.R ** 2 * s.lam) ** (1 / 3)
    centre = s.z_b + (np.arange(40) + 0.5) * s.lam
    w = np.zeros_like(y, dtype=float)
    for yc in centre[centre < s.hoejde + r_d]:
        d = np.abs(y - yc)
        inde = d < r_d
        w[inde] = np.maximum(w[inde], np.sqrt(r_d ** 2 - d[inde] ** 2))
    return w


def lav_billede(s, overproevning=4):
    """Returnér et uint8-gråtonebillede (hoejde × bredde) af den syntetiske stråle."""
    rng = np.random.default_rng(s.seed)
    y = np.arange(s.hoejde, dtype=float)
    halv = np.maximum(radius_profil(s, y), draabe_profil(s, y))
    cx = s.x_c + s.haeldning * (y - s.dyse_y)

    # Baggrund: lodret gradient + bløde "skyer"
    sky = gaussian_filter(rng.normal(size=(s.hoejde // 16 + 1, s.bredde // 16 + 1)), 4)
    sky = zoom(sky / (sky.std() + 1e-9), 16, order=1)[:s.hoejde, :s.bredde]
    bg = (s.baggrund + s.gradient * (y / s.hoejde)[:, None] + s.skyer * sky).astype(np.float32)

    # Strålens mørke, beregnet kun i et bånd om strålen (overprøvet i x)
    img = bg.copy()
    x0 = int(max(0, s.x_c - 200 + min(0.0, s.haeldning * s.hoejde)))
    x1 = int(min(s.bredde, s.x_c + 200 + max(0.0, s.haeldning * s.hoejde)))
    xs = x0 + (np.arange((x1 - x0) * overproevning) + 0.5) / overproevning
    u = (xs[None, :] - cx[:, None]) / np.maximum(halv[:, None], 1e-9)
    inde = np.abs(u) <= 1
    profil = np.where(np.abs(u) > 0.55, 1.0, 1.0 - s.lys_midte)   # mørk rand, lys midte
    kontrast = np.where(u < 0, s.kontrast_v, s.kontrast_h)
    moerke = np.where(inde, profil * kontrast, 0.0)
    moerke = moerke.reshape(s.hoejde, x1 - x0, overproevning).mean(axis=2)
    img[:, x0:x1] -= moerke

    # Dysen: et mørkt bredt legeme over dyse_y
    img[:s.dyse_y, int(s.x_c - 150):int(s.x_c + 150)] -= 30

    img = gaussian_filter(img, s.sloering)
    img += rng.normal(0, s.stoej, img.shape)
    return np.clip(np.rint(img), 0, 255).astype(np.uint8)
