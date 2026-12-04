# Release notes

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
