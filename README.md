# Opbrud af en lodret vandstråle – billedanalyse

Jupyter/Python-program, der i en billedserie af en lodret vandstråle måler

- strålens radius **R**,
- opbrudspunktet **z_b** (px fra billedets top og mm fra dysen) og
- bølgelængden **λ** lige over opbruddet,

og beregner **Λ = λ/R** med tre metoder. Over serien sammenlignes Λ med
Rayleigh–Plateau-teorien: **9,01** (hurtigst voksende forstyrrelse) og **2π**
(grænsen for ustabilitet). Der bruges ingen maskinlæring.

## Kom i gang

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\jupyter-notebook.exe straaleanalyse.ipynb
```

Læg billederne i en mappe, fx `data/serie/`. Sæt `BILLEDMAPPE` og de øvrige
indstillinger i den øverste celle, og kør alle celler. Billeder og resultater
holdes uden for git (se `.gitignore`).

## Output (i `output/`)

| Fil | Indhold |
|---|---|
| `resultater.csv` | Én række pr. billede: fil, z_b (px og mm), R, λ og Λ for hver metode, antal halse, ok, boble og årsag. Skrives løbende. |
| `statistik.csv` | n, middelværdi, standardafvigelse og s/√n for Λ (hver metode) og R (px og mm), samt afvigelse fra 9,01 i %. |
| `histogram_Lambda.png` | Histogram over Λ med linjer ved 9,01 og 2π. |
| `diagnose.png` | Ét billede med kanter, dyse, z_b, analysevindue, halse og 2R(z). |
| `z_b_over_serie.png` | z_b over billednummer; bobler markeret. |
| `kalibrering.png` | Kontrol af skalaen fra linealens halvmillimeterstreger. |

## Algoritme

1. **Indlæs og orientér:** JPEG (Pillow) eller DNG (rawpy) i fuld opløsning. EXIF-rotation anvendes. Er billedet stadig liggende, vælges den rotation, der giver en sammenhængende stråle øverst.
2. **Forbehandl:** beskær til ROI om strålen, gråtone og let gaussisk udglatning.
3. **Centerlinje:** først en robust ret linje (Theil–Sen), derefter midtpunktet mellem de målte kanter, glattet langs strålen, så en svag krumning følges.
4. **Baggrund og støj pr. række** i smalle bånd på hver side af strålen. Venstre og højre side behandles hver for sig, da kanterne kan være forskelligt mørke.
5. **Kanter ved 50 % kontrast:** hver kant findes både udefra og ind og fra midten og ud. Estimaterne kombineres, så hverken en skæv centerlinje eller mørke pletter i baggrunden ødelægger målingen. Kort spring og lav kontrast (under 5 × støj) frasorteres.
6. **Opbrudspunkt z_b:** sidste række i det sammenhængende forløb fra referencezonen og nedad. Huller, som efterfølges af et langt stykke stråle, springes over, fordi dråberne under opbruddet er korte.
7. **Radius:** R = D₀/2, hvor D₀ er mediandiameteren i den stabile del lige over analysevinduet. Strålen tyndes ud af tyngden, så R måles tæt på, hvor λ måles.
8. **Bølgelængde** i et vindue (standard 1200 px) lige over z_b. Trenden fjernes fra D(z), og λ findes med:
   - **halse:** medianafstanden mellem minima i D(z),
   - **autokorrelation:** højeste top i autokorrelationen,
   - **FFT:** største top i amplitudespektret (Hann-vindue, nulpolstret).
9. **Kvalitetsfiltre:**
   - for få halse,
   - for stor andel manglende kanter,
   - bobler: z_b mere end 3 robuste spredninger (1,4826 · MAD) under seriens median.

Fejl i ét billede stopper ikke serien. Billedet får i stedet en række med årsagen.

## Validering

- **Kunstige billeder** med kendt R, λ og z_b (`straaleanalyse/syntetisk.py`) har støj, ujævn baggrund og forskellig mørke på kanterne. R rammes inden for 0,3 px, λ inden for ca. 3 % og z_b inden for ca. 50 px. Kør testene:

  ```powershell
  .\.venv\Scripts\python.exe -m pytest -q
  ```

- **Eksempel 1–3:** R ≈ 24,4–24,8 px (≈ 0,29–0,30 mm), z_b ≈ 5200–5800 px og Λ ≈ 7,9–9,6 afhængigt af metode og billede. Middelværdien over de tre billeder er 8,2–8,5.
- **"Eksempel tidligt":** z_b ≈ 2800 px, markeres som boble.
- **Kalibreringsbilledet:** 83,8 px/mm (forventet ca. 83,6).

## Kendte begrænsninger

- **Dysens position** findes automatisk som stedet, hvor strålen ikke længere kan følges opad, og seriens median bruges. I de mørke eksempelbilleder er toppen af strålen svag og ude af fokus, så det automatiske gæt er usikkert. Sæt helst `DYSE_Y_PX` én gang ud fra diagnoseplottet. Dysen flytter sig ikke i en serie.
- **Strålen tæt på dysen** er ude af fokus i eksemplerne, så diameteren dér overvurderes. R måles derfor lige over analysevinduet.

## Struktur

```
straaleanalyse.ipynb        notebooken, som man kører (indstillinger øverst)
straaleanalyse/
  indstillinger.py          alle parametre med standardværdier
  billede.py                indlæsning, rotation, ROI, udglatning
  kanter.py                 centerlinje, baggrund, kanter, dyse
  opbrud.py                 z_b, stabil del og D0
  boelge.py                 λ med tre metoder
  analyse.py                ét billede, serie, bobler, statistik, CSV
  figurer.py                histogram, diagnoseplot, z_b over serien
  kalibrering.py            px/mm fra linealen
  syntetisk.py              kunstige billeder til validering
tests/                      pytest-tests på kunstige billeder
```
