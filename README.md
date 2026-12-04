# Opbrud af en lodret vandstråle – billedanalyse

En Jupyter-notebook (`straaleanalyse.ipynb`), der i en billedserie af en lodret vandstråle måler

- strålens radius **R** (volumenækvivalent: R = √middel(D²) / 2 i analysevinduet),
- opbrudspunktet **z_b** (px fra billedets top og mm fra dysen) og
- bølgelængden **λ** lige over opbruddet,

og beregner **Λ = λ/R** med tre metoder. Over serien sammenlignes Λ med
Rayleigh–Plateau-teorien: **9,01** (hurtigst voksende forstyrrelse) og **2π**
(grænsen for ustabilitet). Der bruges ingen maskinlæring.

Al kode ligger i notebooken.

## Kom i gang

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\jupyter-notebook.exe straaleanalyse.ipynb
```

1. Læg billedserien i en mappe, og sæt `BILLEDMAPPE` i den øverste celle.
2. Tag et eller flere kalibreringsbilleder med lys forfra og fra samme kameraposition som serien, og læg dem i `data/kalibrering/`. Gennemsnittet af alle billederne bruges. En anden placering sættes i `KALIBRERINGSBILLEDER` (liste af filnavne eller mønstre).
3. Kontrollér `LINEAL_X`: x-området på linealen, hvor alle streger findes.
4. Kør alle celler.

Billeder og resultater holdes uden for git (se `.gitignore`).

## Kørslens trin

| Trin | Hvad der sker |
|---|---|
| 1. Diagnose før kalibrering | Det første billede analyseres for at finde analysevinduets højde og strålens x-position. |
| 2. Kalibrering | Skala (px/mm) måles på linealen i højde med analysevinduet. Dysens nederste kant findes over strålen. Med flere billeder bruges gennemsnittet, og spredningen vises. `SKALA_PX_PR_MM` og `DYSE_Y_PX` kan i stedet sættes fast. |
| 3. Diagnose med kalibrering | Kanter, dyse, z_b, analysevindue, halse og 2R(z) for ét billede. |
| 4. Serien | Alle billeder analyseres; `resultater.csv` skrives løbende. |
| 5. Statistik | n, middelværdi, standardafvigelse og s/√n for Λ og R. |
| 6. Figurer | Histogram over Λ og z_b over serien. |

## Output (i `output/`, figurer i 300 DPI)

| Fil | Indhold |
|---|---|
| `resultater.csv` | Én række pr. billede: fil, z_b (px og mm), R, λ og Λ for hver metode, antal halse, ok, boble og årsag. |
| `statistik.csv` | n, middelværdi, standardafvigelse og s/√n for Λ (hver metode) og R (px og mm), samt afvigelse fra 9,01 i %. |
| `histogram_Lambda.png` | Histogram over Λ med linjer ved 9,01 og 2π. |
| `diagnose.png` | Ét billede med kanter, dyse, z_b, analysevindue, halse og 2R(z). |
| `z_b_over_serie.png` | z_b over billednummer; bobler markeret. |
| `kalibrering_N.png` | Dysens fundne kant, linealens udsnit og spektret for kalibreringsbillede N. |

## Algoritme

1. **Indlæs og orientér:** JPEG eller DNG i fuld opløsning. DNG demosaikeres lineært med rawpy (`gamma=(1, 1)`, `no_auto_bright=True`). EXIF-rotation anvendes, og liggende billeder roteres.
2. **Forbehandl:** beskær til ROI om strålen, gråtone og let gaussisk udglatning.
3. **Centerlinje:** robust ret linje (Theil–Sen), derefter midtpunktet mellem kanterne, glattet langs strålen.
4. **Kanter ved 50 % kontrast:** venstre og højre kant findes hver for sig mod den lokale baggrund på hver side. Hver kant findes både udefra og ind og fra midten og ud, og estimaterne kombineres. Lav kontrast (under 5 × støj) og korte spring frasorteres.
5. **Opbrudspunkt z_b:** sidste række i det sammenhængende forløb. Huller, som efterfølges af et langt stykke stråle, springes over, fordi dråber er korte.
6. **Analysevindue:** 1200 px lige over z_b. Både R og λ måles her.
7. **Radius:** R = √middel(D²) / 2, den volumenækvivalente radius i vinduet.
8. **Bølgelængde:** trenden fjernes fra D(z), og λ findes med tre metoder:
   - halse: medianafstanden mellem minima,
   - autokorrelation: højeste top,
   - FFT: største top i spektret med Hann-vindue.
9. **Kvalitetsfiltre:**
   - for få halse,
   - for stor andel manglende kanter mellem dyse og z_b,
   - bobler: z_b mere end 3 robuste spredninger (1,4826 · MAD) under seriens median.

Fejl i ét billede stopper ikke serien. Billedet får i stedet en række med årsagen.
