# Transferfunktionen nach Feigl et al. (2026) in mHM v6: Test an der Mosel (Pegel Perl) <!--! {#feigl2026_mosel} -->

Stand: 26.12.2026, Branch `feature/feigl-2026-mpr` (Basis `7a5dbdb`).

## 1. Kurzfassung

- Die sieben von Feigl, Herrnegger und Schulz (2026) mit einem VAE erzeugten und publizierten
  Transferfunktionen (KSat, ThetaS mit zwei Fällen, FieldCap, fRoots Wald/pervious,
  maximale Kronenspeicherkapazität) sind in mHM v6 als **optionaler** MPR-Satz implementiert
  (`config_mpr: transfer_function_set = 1`, Standard bleibt `0`). Alle Koeffizienten stammen
  unverändert aus der Publikation; es wurde nichts neu angepasst.
- Die Standardvariante ist nach der Änderung **bitidentisch** zum Ausgangsstand `7a5dbdb`
  (alle Abflüsse, mHM-Ausgaben und MPR-Parameter).
- Mosel/Perl, 1991–1993 nach einem Jahr Warmup, gleiche Antriebe, Standardparameter aus
  `examples/domain_01/parameters.nml`, ohne Nachkalibrierung:

  | Variante | KGE | NSE | logNSE | Bias (PBIAS) | Laufzeit (Release, Median aus 10) |
  |---|---|---|---|---|---|
  | Standard-mHM | 0.386 | 0.623 | 0.669 | −38.8 % | 0.953 s |
  | Feigl et al. (2026) | 0.543 | 0.699 | 0.432 | +39.9 % | 0.975 s |

- **Die höheren KGE-/NSE-Werte sind kein Beleg für bessere Parameter.** Mit den publizierten
  Gleichungen sinkt die Bodenwasserspeicherung auf etwa 2 % des Standards (SMs ≈ 2 mm bzw. 8 mm
  je Horizont, FC < 1 mm), und in 32 von 34 L1-Zellen werden alle Wurzelanteile 0. Die
  Verdunstung sinkt damit von 660 auf 408 mm/a und der Abfluss steigt von 202 auf 461 mm/a.
  Der Standardlauf unterschätzt den Abfluss (−39 %), der Feigl-Lauf überschätzt ihn (+40 %).
  Dass der KGE steigt, liegt vor allem an der höheren Variabilität (alpha 0.53 → 0.81). Die
  Korrelation sinkt (0.931 → 0.890) und der logNSE verschlechtert sich deutlich
  (0.669 → 0.432). In der Originalstudie wurden die Funktionen gemeinsam mit 23 weiteren
  mHM-Parametern kalibriert. Diese Werte sind nicht publiziert, und das Mosel-Gebiet gehörte
  nicht zu den 162 Studiengebieten. Das hier getestete Szenario liegt also außerhalb der
  Bedingungen, unter denen die Funktionen gelernt wurden (Abschnitt 8).

## 2. Quellen und Verifikation

| Quelle | Inhalt / Nutzung | Zugriff |
|---|---|---|
| Feigl, M., Herrnegger, M., Schulz, K. (2026): *Nature Water*, doi:10.1038/s44221-026-00583-3 | Endfassung und Supplement | **nicht abrufbar** (nature.com/springer: HTTP 503, Bot-Sperre); Crossref-Metadaten geladen |
| Research-Square-Preprint v1, doi:10.21203/rs.3.rs-7183457/v1 (CC BY 4.0, 11.08.2025) | Gleichungen (1), (2), Anhang (E3)–(E5), Einheiten, Standard-TFs Kap. 6.3, Versuchsaufbau | `https://www.researchsquare.com/article/rs-7183457/latest.pdf`, SHA-256 `27ff1bb9…cb82dc` |
| GitHub MoritzFeigl/GenAI_for_HLSMs | Umsetzung der TFs in MPR (`01_utility_functions.R`, `08_update_tfs_in_mpr_nml.py`), Prädiktoren (`process_mat_map.py`) | `git clone`, Commit `4b44d5b483b3624a7931f5822f44b0d7b0e95aae` |
| Zenodo 17608038 (GenAI_for_HLSMs v1.0.3) | Archivierter Code zur Studie | `GenAI_for_HLSMs-1.0.3.zip`, SHA-256 `11243dbf…a8ce12` |
| Zenodo 17484550 | laut Autoren „incorrect dataset“ | nicht verwendet |
| Zenodo 16895098 | VAE-Decoder | nicht benötigt (die Latent-Vektoren der Endlösung sind nicht publiziert) |
| MPR 1.0 (git.ufz.de/chs/mpr), `predefined_nmls/mpr_mhm.nml`, `src/mo_mpr_upscale_func.F90` | Umgebung der TFs: Grenzen, Bodendichte-Korrektur, Hochskalierung | `git clone`, Commit `ecddfcfc0dc605be06b0da3db0c4c63cdd7502de` |

Alle externen Dateien liegen unter `/private/tmp/feigl2026/`. Der vorläufige Plan
`../mHM-Feigl-2026-Plan.md` lag außerhalb des freigegebenen Arbeitsverzeichnisses und konnte
nicht gelesen werden. Die Zielparameter und Gleichungen wurden deshalb unabhängig davon an den
oben genannten Quellen geprüft.

**Auswahl des Satzes:** Publiziert ist genau ein vollständiger Satz, nämlich die destillierten
Endfunktionen in Gleichung (1), (2) und (E3)–(E5). Weitere vollständige Sätze, etwa andere
VAE-Latent-Vektoren oder Läufe, sind weder im Repository noch auf Zenodo als Gleichungen
veröffentlicht. Eine Auswahl zwischen Sätzen war daher nicht nötig. Weil die Endfassung in
Nature Water nicht zugänglich war, konnte ich nicht prüfen, ob sich die Gleichungen gegenüber
dem Preprint geändert haben (Abschnitt 8).

## 3. Implementierte Gleichungen

Einheiten laut Publikation: Höhe `dem` in m, `slope` in Grad, Lagerungsdichte `bd` in g cm⁻³,
`sand`/`clay` in %, `lai` dimensionslos, `mat`/`mat_range` in °C. Trigonometrische Funktionen
erhalten die Werte im Bogenmaß, wie publiziert.

| mHM-Größe | Gleichung (Feigl et al., 2026) |
|---|---|
| KSat (Gl. 1) | `70.69·(ln(bd) + lai/mat − 54.67/(tan(dem) − dem − cos(sand) − 19.87))` |
| max. Interzeption (Gl. 2) | `−lai/(tan(ln(lai + 19.66)) − 1)` |
| FieldCap (E3) | `|cos(atan(clay) − slope·sin(1/(mat_range·(91.59 + clay)^19.54)))| / 100` |
| ThetaS, sand < 66.5 % (E4) | `40.71/(42.95·ln(sand)·100)` |
| ThetaS, sand ≥ 66.5 % (E4) | `atan(atan(dem)/(5.26 + tan(dem)/bd − sand/(dem + sin(bd) − 7.04)))/100` |
| fRoots Wald (E5) | `ln(sand)/(100·cos(1/(exp((bd + sand)^31.59)·cos(atan(tan(mat)/(9 + exp(mat)))))))` |
| fRoots pervious (E5) | `26.44·(atan(slope)/(73.57 + atan(dem)))/100` |

Die Faktoren `/100` sind Teil der publizierten Gleichungen. Laut
`update_tfs_in_mpr_nml` (GitHub) entstehen sie, wenn das 90-%-Quantil einer VAE-Funktion die
obere Skalengrenze überschreitet.

Die Umgebung der Funktionen folgt dem Original-Setup (MPR 1.0, `mpr_mhm.nml`, und Feigls
Ersetzungsregeln):

- KSat wird unten auf 1.1 cm d⁻¹ begrenzt. In Bearbeitungshorizonten wird es wie im Standard
  mit `bd_mineral/bd_eff` korrigiert. KSat geht in v6 nur in die Variabilitäten `KsVar_H/V`
  ein (Perkolation, Zwischenabfluss), weil FieldCap nicht mehr aus KSat berechnet wird.
- ThetaS wird auf [0.01, 1] begrenzt. In Bearbeitungshorizonten gilt die effektive
  Lagerungsdichte. Der Fallschwellwert 66.5 % ist der van-Genuchten-Sandschwellwert
  (`vGenu_tresh`).
- Welkepunkt: Der Standard-van-Genuchten-Quotient PW/ThetaS bleibt erhalten und wird auf das
  neue ThetaS angewendet (MPR 1.0: `PWP = ThetaS/max(temp, 1)`).
- fRoots: Landbedeckung 1 nutzt die Wald-, Landbedeckung 3 die pervious-Funktion.
  Versiegelte Flächen (2) behalten die Standardfunktion. `sand` und `bd` werden je
  Modellhorizont mit den Standard-Tiefengewichten `Wd` gemittelt.
- Hochskalierung wie im Standard bzw. in MPR 1.0: harmonisches Mittel für SMs, FC, PW, beta
  und fRoots, arithmetisches Mittel für die Interzeption. Danach folgen die
  Konsistenzschranken FC < SMs und PW < FC sowie die Normierung der Wurzelanteile. Diese
  stehen jetzt gemeinsam in `mpr_constrain_soil_horizons`. Eine Null im harmonischen Mittel
  ergibt wie in MPR 1.0 (`(Σx⁻¹/n)⁻¹` mit IEEE-Arithmetik) den Wert 0. Das wird ohne
  Gleitkomma-Trap explizit ausgewertet.
- `lai` in KSat, ThetaS, FieldCap und fRoots ersetzte Feigl durch eine statische Datei
  `lai_agg`, deren Definition nicht im Repository liegt. Angenommen wird das zeitliche Mittel
  der MPR-LAI-Perioden (hier 12 Monatswerte der LAI-LUT). Die Interzeption nutzt den jeweiligen
  Monats-LAI.
- Die Prädiktoren `mat` und `mat_range` sind nach `process_mat_map.py` definiert:
  Mehrjahresmittel des Jahresmittels bzw. der Jahresspanne (Max − Min) der Monatsmittel der
  Lufttemperatur.
- Unverändert bleiben alle übrigen Parameter und Transferfunktionen, darunter
  Infiltrationsexponent beta, Schnee, PET-Korrektur, Versiegelung und Basisabfluss. Die
  Parameter `canopy_interception_factor` sowie die Wald- und pervious-Wurzelkoeffizienten
  werden im Feigl-Modus nicht verwendet.

## 4. Umsetzung in mHM v6

| Datei | Änderung |
|---|---|
| `src/MPR/mo_mpr_feigl2026.f90` (neu) | elementare Kernel der sieben Gleichungen und `mpr_feigl_soil` (L0-Auswertung je Zelle und Bodenhorizont, Tiefengewichtung, Hochskalierung) |
| `src/MPR/mo_mpr_smhorizons.f90` | Schlussschranken und Wurzelnormierung als `mpr_constrain_soil_horizons` ausgelagert (numerisch identisch) |
| `src/MPR/mo_mpr_helpers.F90` | optionale Prädiktoren in `mpr_helper_soil_moisture`, damit Feigl-Zweig statt `mpr_SMhorizons` |
| `src/MPR/mo_mpr_container.F90` | `transfer_function_set` in `configure` validieren (nur Bodenfeuchte-Fall 1/2, keine Neutronen); in `connect` dem, mat, mat_range prüfen (endlich, mat ≠ 0, mat_range > 0); Slope %→Grad und LAI-Mittel cachen; Interzeption und Bodenfelder in `initialize`; Restart-Attribut `transfer_function_set` |
| `src/domain/mo_exchange_type.F90`, `src/input/mo_input_container.F90` | neue statische L0-Felder `mat`, `mat_range`, von Input aus `mat_path`/`mat_range_path` gelesen |
| `nml-schemas/config_mpr.yml`, `nml-schemas/config_input.yml` | neue Optionen. Generierte Module, Template und `doc/nml` mit nml-tools 0.6 neu erzeugt; `nml-tools check --diff` sauber |
| `src/tests/test_mpr_feigl2026.f90`, `src/tests/run_mpr_feigl2026.cmake` | Kernelwerte gegen unabhängige Python-Referenz (inkl. Grenzfälle); Integrationslauf und Fehlerfälle (fehlendes `mat`, `mat_range ≤ 0`, Bodenfeuchte-Fall 3) |
| `doc/model-overview.md` | kurze Beschreibung der Option |
| `examples/feigl2026_mosel/` | Namelists, Vorverarbeitung, Laufskript, Auswertung und dieser Bericht |

Das parameterunabhängige Caching geschieht in `connect`. `initialize` berechnet die
Feldwerte bei jedem Aufruf neu und liest keine statischen Eingaben erneut ein. Der Lebenszyklus
und die Komponentenreihenfolge bleiben unverändert.

## 5. Experiment Mosel/Perl

- Gebiet: `examples/domain_01`, Mosel bis Pegel Perl (Pegel-ID 00398, `idgauges.asc`). L0 hat
  500 m (288 × 432, 46 545 Landzellen), L1 und Routing haben 24 km (34 L1-Zellen). Der Pegel
  liegt in der Routing-Zelle (x = 3, y = 0).
- Zeitraum: 1990-01-01 bis 1994-01-01, stündlich. Das Jahr 1990 dient als Warmup, ausgewertet
  wird 1991–1993 täglich (n = 1096, keine Fehlwerte in den Beobachtungen).
- Beide Varianten nutzen identische Antriebe (`input/meteo`), Parameter
  (`examples/domain_01/parameters.nml`), Prozesse und Ausgaben. Sie unterscheiden sich nur in
  `transfer_function_set` und den Prädiktorpfaden. Jede Variante läuft in einem eigenen
  Verzeichnis und regionalisiert ihre Parameter frisch (MPR schreibt einen Restart, liest aber
  keinen). Es gab keine Nachkalibrierung.
- Prädiktoren: `mat` und `mat_range` stammen aus `input/meteo/tavg.nc` (24 km, täglich,
  vollständige Jahre 1989–1993) und werden auf L0 übertragen. Die Raster sind exakt
  verschachtelt (48 × 48 L0-Zellen je L2-Zelle). Ergebnis: mat 8.04–10.47 °C (Mittel 9.80),
  mat_range 17.20–19.01 °C (Mittel 18.27).
- Kennzahlen: KGE nach Gupta et al. (2009), NSE, NSE der logarithmierten Abflüsse und PBIAS =
  100·(ΣQsim − ΣQobs)/ΣQobs.

## 6. Datenqualität

- DEM 186–1284 m, ganzzahlig. Slope 0–40 % (Einheit „%“), **ganzzahlig, 23.1 % der L0-Zellen
  haben Slope = 0**. Aspekt −1…359°.
- `morph/lai.nc` enthält in jedem Monat Werte zwischen 2.907 und 3.093 (Mittel 3.000). Das
  sieht nach einem synthetischen Platzhalter aus, nicht nach MODIS-LAI. Deshalb nutzen beide
  Varianten die LAI-LUT (`lai_time_step = 0`). Das LAI-Mittel liegt je Zelle bei 0.044–11.
- `tavg.nc`: 1989-01-01 bis 1993-12-31, keine Fehlwerte, −13.2 bis 28.0 °C.
- Boden-LUT: 1475 Typen. v6 hebt Sand- und Tongehalte < 1 % auf 1 % an, sodass ln(sand) ≥ 0.
- Abflussreihe 00398: täglich 1990–1993, keine Fehlwerte, Mittel 1991–1993 121.2 m³ s⁻¹.

## 7. Ergebnisse

Die Werte stammen aus `evaluate.py`, Release-Build, 10 Wiederholungen je Variante.

| Variante | KGE | NSE | logNSE | PBIAS [%] | r | alpha | beta | Q̄sim [m³/s] | Q̄obs [m³/s] | Laufzeit Median [s] |
|---|---|---|---|---|---|---|---|---|---|---|
| Standard | 0.386 | 0.623 | 0.669 | −38.8 | 0.931 | 0.529 | 0.612 | 74.2 | 121.2 | 0.953 |
| Feigl et al. (2026) | 0.543 | 0.699 | 0.432 | +39.9 | 0.890 | 0.807 | 1.399 | 169.6 | 121.2 | 0.975 |
| Feigl, aus MPR-Restart | 0.543 | 0.699 | 0.432 | +39.9 | 0.890 | 0.807 | 1.399 | 169.6 | 121.2 | 0.882 |

Gebietsmittlere Wasserbilanz 1991–1993 (flächengewichtet, mm/a; Speicher als zeitliches Mittel in mm):

| Variante | PET | aET | Q | QD | QIf | QIs | QB | Recharge | Interzeption | SWC Hor. 1 | SWC Hor. 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Standard | 1544.3 | 660.1 | 201.8 | 18.7 | 20.0 | 79.0 | 84.0 | 88.7 | 0.2 | 69.2 | 237.8 |
| Feigl | 1544.3 | 407.7 | 460.6 | 16.3 | 20.8 | 203.2 | 220.3 | 224.1 | 1.8 | 2.0 | 8.0 |

L1-Parameter aus den MPR-Restarts (min / Mittel / max):

| Parameter | Standard | Feigl et al. (2026) |
|---|---|---|
| max. Interzeption [mm] | 0.046 / 0.66 / 1.53 | 0.29 / 5.53 / 14.32 |
| SMs [mm], Horizont 1 / 2 | 100.9 / 106.3 / 112.6 · 315 / 352 / 376 | 2.00 / 2.00 / 2.04 · 8.00 / 8.00 / 8.02 |
| FC [mm], Horizont 1 / 2 | 50.7 / 76.7 / 92.8 · 145 / 264 / 316 | 0.044 / 0.095 / 0.27 · 0.19 / 0.34 / 1.05 |
| PW [mm], Horizont 1 / 2 | 8.5 / 34.8 / 53.4 · 21.6 / 136 / 196 | 0.043 / 0.091 / 0.21 · 0.18 / 0.33 / 0.69 |
| fRoots [-], Horizont 1 / 2 | 0.51 / 0.59 / 0.64 · 0.36 / 0.41 / 0.49 | 0 / 0.029 / 0.50 · 0 / 0.029 / 0.50 |
| kPerco [d] | 14.9 / 25.7 / 31.4 | 22.0 / 32.4 / 37.6 |
| kSlowFlow [d] | 29.9 / 39.0 / 63.9 | 38.5 / 43.3 / 54.8 |
| alpha [-] | 0.032 / 0.211 / 0.378 | 0.036 / 0.061 / 0.077 |
| unsatThresh [mm] | 13.0 / 22.1 / 44.4 | 72.0 / 80.7 / 83.1 |
| beta, kFastFlow, kBaseFlow | unverändert | unverändert |

**Interpretation**

1. ThetaS: Fall 1 liefert mit den publizierten Koeffizienten etwa 0.002–0.003 und wird fast
   überall auf die Untergrenze 0.01 gesetzt. Daraus folgen SMs = 0.01 × Horizontdicke
   (200 mm bzw. Wurzeltiefe). FieldCap liegt bei etwa cos(atan(clay))/100 ≈ 0.0005. Beides
   ist physikalisch unplausibel klein, ergibt sich aber direkt aus den Gleichungen.
2. fRoots pervious ist proportional zu atan(slope). Weil der Slope hier ganzzahlig ist und
   23 % Nullen enthält, enthält fast jede 24-km-Zelle mindestens eine L0-Zelle mit Gewicht 0.
   Das harmonische Mittel ist dann 0, und zwar in beiden Horizonten von 32 der 34 L1-Zellen.
   Damit entfällt die Transpiration aus dem Boden weitgehend. Das entspricht dem Verhalten
   der Original-MPR-Kette und ist kein Fehler der Implementierung. Die Stärke des Effekts
   hängt aber von der Diskretisierung der Slope-Daten ab.
3. Die Interzeptionskapazität steigt etwa um den Faktor 8. Die Kronenverdunstung kann den
   Wegfall der Bodenverdunstung nur teilweise ausgleichen: aET sinkt um 38 %, Q steigt um 128 %.
4. Der Standardlauf ist selbst unkalibriert und unterschätzt den Abfluss (−39 %). Der bessere
   KGE/NSE der Feigl-Variante kommt daher, dass sich zwei Fehler ausgleichen (höhere
   Abflussvariabilität, geringere Verdunstung). Eine bessere Prozessabbildung lässt sich daraus
   nicht ableiten. Dafür sprechen auch der schlechtere logNSE (Niedrigwasser) und die geringere
   Korrelation.

## 8. Einschränkungen

- Die Gleichungen stammen aus dem Preprint, weil Endfassung und Supplement nicht abrufbar
  waren. Abweichungen in der Endfassung kann ich nicht ausschließen.
- Feigl et al. kalibrierten die sieben Funktionen gemeinsam mit 23 numerischen
  mHM-Parametern (mHM 5.11, 4 km, 162 deutsche Gebiete, Training 2014–2019). Diese Werte sind
  nicht veröffentlicht. Hier wurden stattdessen die v6-Standardparameter genutzt, und die
  Auftragsvorgabe schloss eine Nachkalibrierung aus. Die Mosel bei Perl war kein Studiengebiet,
  die Auflösung weicht ab (L1 24 km), und die Prädiktoren mat/mat_range beruhen auf groben
  24-km-Antrieben über nur fünf Jahre (1989–1993).
- Getroffene Annahmen:
  - `lai_agg` wird als zeitliches LAI-Mittel interpretiert (Definition nicht veröffentlicht).
  - Slope wird von % in Grad umgerechnet (Publikation: Grad; mHM-Eingabe: %).
  - Die Grenzwerte (KSat ≥ 1.1; ThetaS in [0.01, 1]), der Welkepunkt-Quotient und die
    Hochskalierung folgen dem öffentlichen MPR-1.0-mHM-Template, nicht einer veröffentlichten
    Laufkonfiguration der Studie.
  - Versiegelte Flächen nutzen die Standard-Wurzelfunktion.
- `tan(dem)` mit dem in Metern gemessenen Wert im Bogenmaß reagiert extrem empfindlich auf
  kleine Höhenänderungen und hat Polstellen. KSat und ThetaS-Fall 2 sind daher numerisch
  „zufällig“ über die Höhe verteilt. Die Interzeptionsfunktion hat bei LAI ≈ 31.1 eine
  Polstelle; die LUT reicht hier nur bis 12.
- Nicht unterstützt (mit Fehlermeldung abgefangen): Bodenfeuchte-Fälle 3/4 (Jarvis/Feddes mit
  FC-abhängigen Wurzeln) und Neutronen. Global- oder Mehrgebietsläufe wurden nicht getestet.
- Laufzeit: Das Testgebiet ist sehr klein. Der Mehraufwand der Feigl-Variante beträgt etwa
  +0.02 s (+2.3 %) bei rund 1 s Gesamtlaufzeit und entfällt fast ganz auf die einmalige
  Regionalisierung. Im OpenMP-Build mit 4 Threads dauern beide Varianten etwa 12.6 s, gegenüber
  1.2–1.7 s mit einem Thread. Dieser Thread-Overhead besteht unabhängig von dieser Änderung im
  vorhandenen Code und betrifft beide Varianten gleich.
- pFUnit war lokal nicht installiert. Die `.pf`-Tests wurden nicht ausgeführt; die neuen Tests
  sind eigenständige Programme bzw. CTest-Skripte.
- Doxygen wurde lokal nicht neu erzeugt.

## 9. Regressionen und Prüfungen

| Prüfung | Ergebnis |
|---|---|
| `nml-tools generate` + `nml-tools check --diff` (0.6.0) | sauber |
| Debug-Build (seriell), `ctest --test-dir debug` | 39/39 bestanden (inkl. `test_mpr_feigl2026`, `test_mpr_feigl2026_run`) |
| `CI-scripts/run_v6_namelists.sh --log-dir logs_v6 ./debug/app/mhm` | alle 36 Szenarien erfolgreich |
| Standardvariante gegen Baseline `7a5dbdb` (gleicher Compiler, Debug) | bitidentisch: `mrm_output.nc`, `mhm_output.nc`, `mpr_restart.nc` |
| OpenMP-Debug, 1 vs. 4 Threads (Feigl) | MPR-Restart und Abfluss bitidentisch; `ctest -R "feigl|mpr|soil|forward"` mit 4 Threads bestanden |
| Seriell gegen OpenMP mit 1 Thread (Feigl) | bitidentisch |
| Debug gegen Release (Feigl) | max. Abweichung Abfluss 3.4e-13 m³/s, Parameter ≤ 2e-13 |
| Restart: Feigl-Parameter aus MPR-Restart statt neu regionalisiert | Abfluss identisch (max. Abweichung 0) |
| Unabhängige Python-Nachrechnung von `L1_maxInter` (LUT-LAI, Gl. 2, arithmetisches Mittel) | max. relative Abweichung 6.2e-14 (34 Zellen × 12 Monate) |
| Fehlerfälle | `MPR: mat has no provider.`, `mat_range must be positive …`, `requires soil_moisture process case 1 or 2.` jeweils mit Exit-Code ≠ 0 |

## 10. Reproduktion

Umgebung: macOS, Homebrew GNU Fortran 16.2.0, CMake 4.5.2, netCDF-Fortran 4.6.4 (`nf-config`),
FORCES lokal unter `/Users/thober/Documents/PET/FORCES` (0.12.1-dev0+5192251) sowie Python mit
numpy und netCDF4 (hier in einer lokalen venv mit nml-tools 0.6.0).

```bash
# Builds (FORCES lokal; dieses CMake nutzt CPM_forces_SOURCE)
cmake -S . -B debug -DCMAKE_BUILD_TYPE=Debug -DMHM_BUILD_DRIVER=ON -DMHM_BUILD_TESTING=ON \
  -DBUILD_TESTING=ON -DMHM_WITH_OpenMP=OFF -DCPM_forces_SOURCE=/Users/thober/Documents/PET/FORCES
cmake --build debug --parallel 4
ctest --test-dir debug --output-on-failure
bash CI-scripts/run_v6_namelists.sh --log-dir logs_v6 ./debug/app/mhm
cmake -S . -B release -DCMAKE_BUILD_TYPE=Release -DMHM_BUILD_DRIVER=ON -DMHM_WITH_OpenMP=OFF \
  -DCPM_forces_SOURCE=/Users/thober/Documents/PET/FORCES
cmake --build release --parallel 4 --target mhm

# Experiment: Prädiktoren, drei getrennte Läufe (Standard, Feigl, Feigl aus Restart), Auswertung
bash examples/feigl2026_mosel/run_experiment.sh release/app/mhm runs_feigl2026/release python3 10
# -> runs_feigl2026/release/evaluation.md

# Feldprüfung und Vergleiche
python3 examples/feigl2026_mosel/verify_interception.py examples/domain_01/input \
  runs_feigl2026/release/feigl/restart/mpr_restart.nc
python3 examples/feigl2026_mosel/compare_runs.py <referenz.nc> <kandidat.nc>

# OpenMP (1 und 4 Threads)
cmake -S . -B openmp_debug -DCMAKE_BUILD_TYPE=Debug -DMHM_BUILD_DRIVER=ON -DMHM_BUILD_TESTING=ON \
  -DBUILD_TESTING=ON -DMHM_WITH_OpenMP=ON -DCPM_forces_SOURCE=/Users/thober/Documents/PET/FORCES
cmake --build openmp_debug --parallel 4
bash examples/feigl2026_mosel/run_experiment.sh openmp_debug/app/mhm runs_feigl2026/omp1 python3 1 1
bash examples/feigl2026_mosel/run_experiment.sh openmp_debug/app/mhm runs_feigl2026/omp4 python3 1 4
```

Für die Baseline wurde der Stand `7a5dbdb` per `git ls-tree`/`git cat-file` in ein separates
Verzeichnis exportiert und mit identischen Optionen gebaut. Der Standardlauf ohne die neue
Option (`transfer_function_set` entfernt) wurde dann mit `compare_runs.py` verglichen.
Laufverzeichnisse und NetCDF-Ausgaben sind nicht eingecheckt.

Minimale Namelist-Änderung gegenüber dem Standard (`mhm_feigl.nml`):

```fortran
&config_input
  mat_path               = "predictors/mat.nc"
  mat_range_path         = "predictors/mat.nc"
/
&config_mpr
  transfer_function_set  = 1
/
```
