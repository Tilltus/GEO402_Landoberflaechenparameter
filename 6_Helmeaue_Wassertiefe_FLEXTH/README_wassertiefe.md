# Helmeaue: Wassertiefen mit FLEXTH

Dieses Paket ergänzt eine Sentinel-1-B-Kandidatenmaske um **geschätzte Überflutungstiefen über dem Gelände in Metern**. Es ist ein eigenes lokales Python-Verfahren nach der Flächenerkennung und deren Prüfung. Eine Tiefenkarte wird für einen Ereignistermin berechnet; die anderen Termine lassen sich mit denselben Einstellungen anschließend bearbeiten.

## 1. Dateien und Start

Den **gesamten Inhalt** des ZIP-Pakets in `VSC_Skripte` entpacken. `03_helmeaue_wassertiefe.py`, `flexth_mit_diagnostik.py`, `FLEXTH_quelle.json` und der Ordner `flexth_original` müssen zusammenbleiben.

In der aktivierten virtuellen Umgebung:

```powershell
python -m pip install -r requirements_wassertiefe.txt
```

Im Kopf von `03_helmeaue_wassertiefe.py` mindestens die beiden Eingaben setzen:

```python
KANDIDAT_TIF = Path(r"D:\MEIN_ORDNER\MEINE_DATEI_20240106_A117_51989_B.tif")
HOEHENMODELL_TIF = Path(r"D:\MEIN_ORDNER\DGM.tif")
HOEHENMODELL_TYP = "DTM"
```

`DTM` bedeutet ein tatsächliches Geländemodell. Quelle, Aufnahmejahr, ursprüngliche Auflösung und Höhenbezug in `HOEHENMODELL_INFO` bzw. `VERTIKALBEZUG` dokumentieren. Außerdem den Stand der Flächenvalidierung bei `FLUT_VALIDIERUNG` eintragen. Dies sind Metadaten für das Laufprotokoll.

```powershell
python 03_helmeaue_wassertiefe.py
```

Alternativ ohne Änderungen an den Pfadvariablen:

```powershell
python 03_helmeaue_wassertiefe.py --kandidaten "D:\MEIN_ORDNER\B.tif" --dem "D:\MEIN_ORDNER\DGM.tif" --dem-typ DTM
```

Die B-Datei muss ein einzelnes Band in EPSG:25832 mit quadratischen Meterpixeln enthalten: `1` Kandidat, `0` ohne Kandidat, `255/NoData` unbekannt. Der vorhandene 10-m-Export erfüllt diese Struktur. Die Tiefen- und Häufigkeitsdiagnostik des früheren Skripts sind keine geeigneten Ersatz-Eingaben.

## 2. Falls noch kein DGM vorhanden ist

Für einen **technischen Probelauf** enthält das Skript einen optionalen GEE-Export von `COPERNICUS/DEM/GLO30_2024_1`:

```powershell
python -m pip install earthengine-api
python 03_helmeaue_wassertiefe.py --export-gee-testdem
```

Dafür zuerst `KANDIDAT_TIF` setzen und `EE_PROJECT` prüfen. Der Export startet nur mit diesem ausdrücklichen Schalter. Die Aufgabe unter <https://code.earthengine.google.com/tasks> verfolgen; anschließend die TIFF aus dem Drive-Ordner `GEO402_Helmeaue` nach `Inputs/Hoehenmodell` herunterladen. Neben dem vorgesehenen Dateinamen legt das Skript dort bereits ein JSON mit Herkunft, Höhenbezug und Rasterinformationen ab.

Danach den heruntergeladenen Pfad bei `HOEHENMODELL_TIF` eintragen, `HOEHENMODELL_TYP = "DSM_TEST"` verwenden und das Skript **ohne** den Export-Schalter starten.

GLO-30 beschreibt Oberflächen einschließlich Vegetation und Gebäuden. Es ist kein lokal erhobenes, bereinigtes DGM. Der Export wird zwar an das 10-m-B-Raster angepasst, die ursprüngliche Information bleibt ungefähr 30 m aufgelöst. Für Tiefen an einzelnen Gebäuden, Deichen oder Straßen sollte ein geeigneteres DGM eingesetzt werden. GEE stellt Daten bereit; die Verfügbarkeit ersetzt nicht die Eignungsprüfung.

Der optionale GEE-Export wurde hier nicht in einem angemeldeten Nutzerkonto ausgeführt. Der lokale Tiefenworkflow ist mit künstlichen Beispieldaten geprüft.

## 3. Umsetzung und Entscheidungen

Die numerische Grundlage ist der veröffentlichte FLEXTH-Code. Das Paket enthält die ursprüngliche Datei und eine Fassung, die am Ende ausschließlich bereits berechnete Diagnosearrays zurückgibt. Ein Quelltextvergleich und ein Test auf identische Originalausgaben sichern diese Trennung ab. Commit und Prüfsummen stehen in `FLEXTH_quelle.json`; die vollständige Änderung steht in `FLEXTH_Aenderungen.diff`.

Der Projektadapter richtet das Höhenmodell am B-Raster aus, erzeugt die Ausschlussmaske und ruft FLEXTH auf. Er behandelt B-NoData, fehlende Höhen und die äußere Rastergrenze als ungeeignete Trockenränder. JRC-Dauerwasser ist in B schon ausgeschlossen und bleibt hier unbekannt.

FLEXTH schätzt einen Wasserstand pro zusammenhängender Flutfläche aus geeigneten Randhöhen. Für diesen Lauf wird seine IDW-Variante `method_A` verwendet. Diese Methodenbezeichnung hat nichts mit der B-Variante deiner früheren JRC-Maskierung zu tun.

Folgende Parameter sind offengelegt:

| Einstellung | Wert | Einordnung |
|---|---:|---|
| Maximales Randgefälle | 0,1 m/m | 10 %, ungefähr 5,71°; ein anderer Filter als der frühere Clement-Geländefilter |
| Randnachbarn | bis 200 | Für die Distanzgewichtung |
| Distanzexponent | 1 | Gewicht nimmt mit der Entfernung ab |
| Mindestzahl geeigneter Randpixel | 10 | Darunter kennzeichnet das Skript eine Ersatzschätzung |
| Quantil für Ersatzschätzung | 0,98 | Wasserstand aus den Höhen innerhalb der jeweiligen Teilfläche |
| Tiefenzuschlag | 10 cm | Algorithmische Festlegung, keine Messung |
| Maximale Ausweitungsdistanz | 0 km | In diesem Basisschritt keine topografische Ausweitung |
| Zusätzlicher flächenabhängiger Lückenschluss | 0 km² | Deaktiviert |

Das eingebaute morphologische Closing des Originalcodes bleibt wirksam. Es kann kleine Löcher und Lücken schließen und damit auch die Interpolation beeinflussen. Die interne Maske wird deshalb separat ausgegeben. Die Haupt-Tiefenkarte enthält dennoch ausschließlich Pixel, die in deiner ursprünglichen B-Maske den Wert 1 hatten.

Für die ursprünglichen Kandidaten entspricht die ausgegebene Tiefe bei gültiger Schätzung im Wesentlichen:

**Tiefe = max(geschätzter Wasserstand − Geländehöhe, 0) + 0,10 m.**

Der Zuschlag ist der dokumentierte FLEXTH-Parameter `WD_STAR_CM`, hier in der Standardeinstellung. Der ausgegebene Wasserstand `wasserstand_vor_zuschlag_m.tif` enthält diesen Zuschlag nicht. Der vertikale Höhenbezug des DGM bleibt erhalten; das Skript wandelt beispielsweise NHN nicht in EGM2008 um.

## 4. Ausgaben lesen

Jeder Lauf bekommt einen neuen Unterordner unter `Wassertiefe_Ergebnisse`.

| Datei | Nutzung |
|---|---|
| `wassertiefe_FLEXTH_m.tif` | Gesamte Tiefenschätzung innerhalb der ursprünglichen Kandidaten, einschließlich markierter Ersatzwerte |
| `wassertiefe_randgestuetzt_m.tif` | Teilmenge ohne die in der Statuskarte markierten Ersatz-/Mindestwertfälle |
| `wasserstand_vor_zuschlag_m.tif` | Geschätzte Wasseroberfläche im Höhenbezug des DGM |
| `tiefen_status.tif` | Herkunft und problematische Fälle der Schätzung |
| `FLEXTH_interne_maske.tif` | Einfluss der internen Maskenbearbeitung |
| `randpunkte_FLEXTH.tif` | Geeignete innere Randpixel, die FLEXTH verwendet hat |
| `kennzahlen.csv` | Kandidatenfläche, berechnete Fläche, Ersatzflächen und Tiefenstatistik |
| `teilflaechen.csv` | Kennzahlen nach intern zusammenhängenden Flächen |
| `protokoll.json` | Parameter, Quellenstand, Eingaben, Softwareversionen und Prüfsummen |
| `ergebnis.txt` | Lesbare Zusammenfassung mit Legenden und Einschränkungen |

Die Rohdateien unter `flexth_rohausgabe` verwenden die ursprünglichen FLEXTH-Konventionen; insbesondere enthält `WD_*.tif` **Zentimeter**. Für die Weiterarbeit die oben genannten Hauptdateien in Metern verwenden.

Die Statuswerte bedeuten:

| Wert | Bedeutung |
|---:|---|
| 0 | Gültiger B-Pixel ohne Kandidat; keine Tiefenschätzung vorgenommen |
| 1 | Randgestützte Schätzung mit positiver Rohtiefe |
| 2 | Ersatzschätzung aus Innenhöhen |
| 3 | Nichtpositive Rohtiefe; algorithmischer Mindestwert |
| 4 | Kombination aus Innenhöhen-Ersatz und Mindestwert |
| 5 | Kandidat ohne gültige Geländehöhe |
| 6 | Kandidat ohne endliche Modellschätzung |
| 255 | Keine gültige B-Beobachtung |

Status 1 bedeutet **nicht**, dass die Tiefe bereits validiert oder hinreichend genau ist. Die Statuskarte beschreibt den Rechenweg, keine statistischen Konfidenzintervalle. In der eigentlichen Tiefenkarte ist außerhalb der berechneten Kandidaten NoData gesetzt; dies ist nicht als 0 m Wassertiefe auszulegen.

In QGIS zunächst `wassertiefe_FLEXTH_m.tif` mit Einkanal-Pseudofarbe darstellen. 0–3 m können als erste Darstellungsgrenzen dienen. Höhere Werte gesondert prüfen. `tiefen_status.tif` daneben legen und die Ergebniswerte an Gewässerrändern, Dämmen, Straßen und Siedlungen kontrollieren.

## 5. Weiter zur Tiefenprüfung und Schadensanalyse

Die EMS-Datei `waterDepthA.tif` wird **nicht als Eingangshöhe oder zur Berechnung deiner Tiefen** verwendet. Sie kann später als eigener, ebenfalls modellierter Vergleich dienen. Für MONIT03 liegt eine andere Aufnahmezeit vor als für deine B-Karte vom 6. Januar. Der Vergleich muss auf passende Überflutungsflächen, Einheiten und gemeinsam gültige Pixel begrenzt werden. Eine gute Flächenübereinstimmung bestätigt nicht automatisch die Tiefen.

Die Schätzung beschreibt Wasser über dem Gelände in Überflutungsflächen. Sie rekonstruiert weder den Grund des Stausees Kelbra noch Flussbathymetrie. Tiefen allein liefern auch keine Fließgeschwindigkeit, Brückensicherheit oder Euro-Schäden. Für den anschließenden JRC-Schadensansatz kommen passende Nutzungs-/Objektklassen, Schadensfunktionen und gegebenenfalls Wertansätze hinzu. Bevölkerungsexposition bleibt zunächst eine Überlagerung mit Wohnbevölkerung, keine Zählung tatsächlich anwesender Personen.

## 6. Reproduzierbarkeit

Die enthaltenen Tests verwenden ausschließlich künstliche Daten. Sie prüfen unter anderem NoData, Meter/Zentimeter, Ersatzfälle, den Bezug zum Originalcode, eine vertikale Verschiebung des DGM und die GeoTIFF-Ausgaben:

```powershell
python tests/test_wassertiefe.py
```

Die Hauptabhängigkeiten des hier getesteten Python-3.12-Laufs stehen zusätzlich in `requirements_getestet.txt`. Jeder eigene Lauf protokolliert seine tatsächlichen Versionen. Kein Testlauf ist eine Validierung deiner Helmeaue-Tiefen.

FLEXTH steht unter EUPL-1.2; Lizenz und Hinweise liegen in `flexth_original`. Der mitgelieferte Projektadapter wird ebenfalls unter EUPL-1.2 bereitgestellt. Der Originalstand ist vom 14.07.2025, also eine nach Veröffentlichung weiterentwickelte Codefassung; die Arbeit sollte Paper, Code-Commit und die hier gewählten Parameter nennen.

Quellen:

- Betterle, A. & Salamon, P. (2024): [Water depth estimate and flood extent enhancement for satellite-based inundation maps](https://doi.org/10.5194/nhess-24-2817-2024).
- [Offizielles FLEXTH-Repository](https://code.europa.eu/floods/floods-river/flexth).
- [GEE-Dokumentation Copernicus DEM GLO-30 2024_1](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1).
- [Copernicus EMSR712](https://mapping.emergency.copernicus.eu/activations/EMSR712/download).
