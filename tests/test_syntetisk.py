"""Validering på kunstige billeder med kendte værdier.

Kør med:  python -m pytest -q
"""
import numpy as np
import pandas as pd
import pytest
from PIL import Image

from straaleanalyse import Indstillinger, analyser_fil, analyser_graa, analyser_serie, marker_bobler
from straaleanalyse.syntetisk import SyntetiskStraale, lav_billede

BREDDE, XC = 1200, 600           # smalle billeder gør testene hurtige


def ind(**kw):
    return Indstillinger(roi_x=XC, **kw)


def straale(**kw):
    return SyntetiskStraale(bredde=BREDDE, x_c=XC, **kw)


@pytest.mark.parametrize("kw", [
    dict(),
    dict(R=20, lam=170, seed=1),
    dict(R=28, lam=260, z_b=5800, seed=2),
    dict(stoej=6, seed=3),
    dict(kontrast_v=40, kontrast_h=18, seed=4),     # meget forskellige kanter
    dict(haeldning=-0.01, seed=5),                   # skrå stråle
])
def test_kendte_vaerdier(kw):
    s = straale(**kw)
    r, _ = analyser_graa(lav_billede(s), ind(), "syn")
    assert r["ok"], r["aarsag"]
    assert r["R_px"] == pytest.approx(s.R, abs=0.7)
    assert abs(r["z_b_px"] - s.z_b) < 0.3 * s.lam
    for m in ("halse", "autokorr", "fft"):
        assert r[f"lambda_{m}_px"] == pytest.approx(s.lam, rel=0.06), m
        assert r[f"Lambda_{m}"] == pytest.approx(s.lam / s.R, rel=0.07), m


def test_dyse_findes():
    s = straale(dyse_y=600, seed=6)
    r, _ = analyser_graa(lav_billede(s), ind(), "syn")
    assert abs(r["dyse_y_px"] - s.dyse_y) < 60


def test_liggende_billede_roteres(tmp_path):
    """Liggende billede uden EXIF: rotationen findes automatisk."""
    s = straale(seed=7)
    g = lav_billede(s)
    sti = tmp_path / "liggende.png"
    Image.fromarray(np.rot90(g, k=1)).save(sti)      # 90° mod uret
    r, _ = analyser_fil(sti, ind())
    assert r["rotation"] == 90
    assert r["R_px"] == pytest.approx(s.R, abs=0.7)


def test_jpeg_virker(tmp_path):
    s = straale(seed=8)
    sti = tmp_path / "billede.jpg"
    Image.fromarray(lav_billede(s)).save(sti, quality=92)
    r, _ = analyser_fil(sti, ind())
    assert r["ok"], r["aarsag"]
    assert r["R_px"] == pytest.approx(s.R, abs=0.7)


def test_fejl_giver_raekke_ikke_crash(tmp_path):
    (tmp_path / "oedelagt.jpg").write_bytes(b"ikke et billede")
    r, _ = analyser_fil(tmp_path / "oedelagt.jpg", ind())
    assert not r["ok"] and r["aarsag"].startswith("fejl")

    tomt = np.full((8160, BREDDE), 80, np.uint8)        # ingen stråle
    r, _ = analyser_graa(tomt, ind(), "tomt")
    assert not r["ok"] and r["aarsag"].startswith("fejl")


def test_bobler_markeres():
    z = [5000, 5040, 4980, 5010, 4960, 5030, 4990, 3900, 5020, 5005]
    df = pd.DataFrame({"z_b_px": z, "ok": True, "aarsag": "", "boble": False})
    marker_bobler(df, Indstillinger())
    assert df["boble"].tolist() == [zz == 3900 for zz in z]
    assert not df.loc[7, "ok"] and "boble" in df.loc[7, "aarsag"]


def test_serie_med_boble(tmp_path):
    """En lille serie, hvor ét billede har tidligt opbrud."""
    mappe = tmp_path / "serie"
    mappe.mkdir()
    for i, z_b in enumerate([5000, 5060, 4950, 5020, 3800, 4990]):
        g = lav_billede(straale(z_b=z_b, seed=10 + i))
        Image.fromarray(g).save(mappe / f"b{i:02d}.png")
    filer = sorted(mappe.glob("*.png"))
    df = analyser_serie(filer, ind(), tmp_path / "resultater.csv", fremskridt=False)
    assert df["boble"].tolist() == [False, False, False, False, True, False]
    assert (tmp_path / "resultater.csv").exists()
    assert df.loc[~df["boble"], "ok"].all()
