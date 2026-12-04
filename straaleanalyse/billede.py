"""Indlæsning, rotation, beskæring og udglatning af billeder."""
from pathlib import Path

import numpy as np
from PIL import Image, ImageOps
from scipy.ndimage import gaussian_filter, uniform_filter1d

RAW_ENDELSER = {".dng", ".raw", ".nef", ".cr2", ".cr3", ".arw"}


def indlaes_graa(sti):
    """Indlæs et billede som gråtone i fuld opløsning med EXIF-rotation anvendt.

    JPEG giver uint8 (0–255); RAW giver float32 skaleret til 0–255.
    """
    sti = Path(sti)
    if sti.suffix.lower() in RAW_ENDELSER:
        return _indlaes_raw(sti)
    with Image.open(sti) as im:
        im = ImageOps.exif_transpose(im)
        return np.asarray(im.convert("L"))


def _indlaes_raw(sti):
    """Demosaik en RAW/DNG-fil med rawpy (rotation fra filen anvendes)."""
    import rawpy
    with rawpy.imread(str(sti)) as raw:
        rgb = raw.postprocess(use_camera_wb=True, output_bps=16)
    vaegte = np.array([0.299, 0.587, 0.114], dtype=np.float32)
    return (rgb.astype(np.float32) @ vaegte) * (255.0 / 65535.0)


def roter(g, vinkel):
    """Rotér billedet `vinkel` grader med uret (0, 90, 180 eller 270)."""
    return np.rot90(g, k=(-int(vinkel) // 90) % 4)


def udtag_roi(g, ind):
    """Beskær til et lodret bånd om strålen. Returnerer (roi som float32, x-forskydning)."""
    x0 = max(0, ind.roi_x - ind.roi_halvbredde)
    x1 = min(g.shape[1], ind.roi_x + ind.roi_halvbredde)
    if x1 - x0 < 4 * ind.vindue_halvbredde:
        raise ValueError("ROI ligger uden for billedet eller er for smal")
    return g[:, x0:x1].astype(np.float32), x0


def straale_kontinuitet(roi):
    """Andel af rækkerne i øverste del (15–45 %) hvor der ses en tydelig mørk stråle.

    En sammenhængende stråle giver næsten 1; dråber eller ingen stråle giver mindre.
    Bruges til at vælge rotationsretning for liggende billeder.
    """
    gs = gaussian_filter(roi, (4, 3))
    lokal = gs - uniform_filter1d(gs, 151, axis=1, mode="nearest")
    h = lokal.shape[0]
    del_ = lokal[int(0.15 * h):int(0.45 * h)]
    stoej = 1.4826 * np.median(np.abs(del_ - np.median(del_)))
    return float(np.mean(del_.min(axis=1) < -5 * max(stoej, 1e-3)))


def orienter(g, ind):
    """Sørg for at billedet står op med dysen øverst. Returnerer (billede, rotation)."""
    if str(ind.rotation) != "auto":
        v = int(ind.rotation)
        return roter(g, v), v
    if g.shape[0] >= g.shape[1]:
        return g, 0
    # Liggende billede uden brugbar EXIF: prøv begge retninger, vælg den med
    # en sammenhængende stråle i den øverste del af ROI'en.
    kandidater = [90, 270]
    score = [straale_kontinuitet(udtag_roi(roter(g, v), ind)[0]) for v in kandidater]
    v = kandidater[int(np.argmax(score))]
    return roter(g, v), v


def forbehandl(roi, ind):
    """Let gaussisk udglatning af støj."""
    return gaussian_filter(roi, ind.udglatning_sigma)
