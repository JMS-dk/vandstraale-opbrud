# Release notes

Ændringer siden første push (commit `ff2eacc`), nyeste først.

## 2026-12-04 – Kalibreringsmappe

### Ændret
- **Kalibreringsbilleder læses nu fra mappen `data/kalibrering/`.** `KALIBRERINGSBILLEDER` er som standard `["data/kalibrering/*.jpg"]`, så alle billeder i mappen bruges, og gennemsnittet tages. Før pegede indstillingen på ét bestemt billede i `data/eksempler/`. Andre placeringer kan stadig angives som en liste af filnavne eller mønstre.
- README beskriver den nye placering.

### Afprøvet
Kalibreringen er kørt på fire kalibreringsbilleder fra test-datasættet:

| Billede | Skala [px/mm] | Dyse [px fra top] |
|---|---|---|
| Pixel density kalibrering | 84,08 | 351 |
| kalibrering 2 | 84,05 | 352 |
| kalibrering 3 | 84,05 | 354 |
| kalibrering 4 | 84,03 | 352 |
| **Gennemsnit** | **84,05 ± 0,02** | **352,3 ± 1,3** |

Skalaen er målt i højde med analysevinduet (y = 4036–5211 px). Resultaterne for eksempelbillederne er uændrede: R ≈ 24,1 px (0,287 mm), og Λ er 8,37 (halse), 8,67 (autokorrelation) og 8,67 (FFT).

### Ikke afprøvet
- Lineær indlæsning af DNG-filer, da der endnu ikke er en DNG-fil at teste på.

## 2026-12-04 – Rettelser efter første test

Ændringer i forhold til den version, der blev afprøvet på testserien med 213 billeder.

### Ændret
- **Al kode ligger nu i `straaleanalyse.ipynb`.** Python-pakken `straaleanalyse/` er fjernet, og notebooken er selvstændig.
- **R er nu volumenækvivalent:** R = √middel(D²) / 2, målt i samme analysevindue som λ. Før var R = D₀/2 fra en stabil del over vinduet. Tyngdens udtynding af strålen og uskarphed længere oppe påvirker derfor ikke længere R.
- **DNG-filer læses lineært:** `raw.postprocess` kaldes med `gamma=(1, 1)` og `no_auto_bright=True`. Billedet skaleres derefter lineært, så 99,9 %-fraktilen bliver 255.
- **Skalaen måles på linealen i højde med analysevinduet** i stedet for over hele linealens længde.
- **Dysens position aflæses automatisk fra kalibreringsbilleder med lys forfra.** Det erstatter gættet ud fra, hvor strålen bliver synlig i de mørke seriebilleder, som afveg markant. Dysens kant er den kraftigste lodrette kant i et bånd om strålen, som ikke også findes ±300 px til siderne.
- **Flere kalibreringsbilleder:** skala og dyse beregnes for hvert billede, og gennemsnittet bruges. Spredningen vises.
- **Ny rækkefølge i notebooken:** diagnose → kalibrering → diagnose med kalibrering → serie → statistik → figurer. Kalibreringen skal kende analysevinduets højde og strålens x-position fra diagnosen.
- **Figurer gemmes i 300 DPI.** For hvert kalibreringsbillede gemmes en figur (`kalibrering_N.png`) med dysens kant, linealens udsnit og spektret.
- **`SKALA_PX_PR_MM` og `DYSE_Y_PX`** er nu `None` som standard, så værdierne tages fra kalibreringen. De kan stadig sættes fast.

### Fjernet
- Kunstige billeder til validering (`syntetisk.py`) og pytest-testene.
- Kolonnerne `R_stabil_px` og `R_vindue_px` i `resultater.csv`; kun `R_px` og `R_mm` er tilbage.
- Den automatiske dysedetektion i seriebillederne.

### Resultater på eksempelbillederne
Med ét kalibreringsbillede: skala 84,08 px/mm og dyse ved y = 351 px. For de tre billeder, der er ok, er R ≈ 24,1 px (0,287 mm), og Λ er 8,37 (halse), 8,67 (autokorrelation) og 8,67 (FFT). Det er 4–7 % under teoriens 9,01. "Eksempel tidligt" frasorteres som boble.

### Værd at holde øje med
- Andelen af manglende kanter regnes fra dysen og ned. Da dysen nu ligger højere, i den mørke og uskarpe top af de gamle billeder, er andelen steget til 13–15 %. Grænsen for frasortering er 20 %. Med bedre belysning bør andelen falde.
