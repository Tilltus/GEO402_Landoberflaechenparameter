# Winterhochwasser 2023/24 in der Helmeaue

GEO402 · Universität Jena · Wintersemester 2026/27

Welche Flächen zeigen an vier Sentinel-1-Terminen Hinweise auf Überflutung, welche Tiefen ergeben sich aus dem Gelände und wie viele Menschen wohnen schätzungsweise auf den erkannten Flächen?

## Datenherkunft und Eingabedaten

Die Pfade beziehen sich auf das Hauptverzeichnis des Projekts. Die vier Skripte nutzen dieselbe Gebietsgrenze und dieselben B-Masken. Große Eingangsdaten werden lokal unter `input/` abgelegt. Leere Verzeichnisse enthalten jeweils eine Platzhalterdatei `.gitkeep`.

| Datensatz | Herkunft | Auswahl und Aufbereitung | Pfad unter `input/` |
|---|---|---|---|
| Untersuchungsgebiet | Eigene Abgrenzung in [QGIS](https://qgis.org/) | Polygon für die Helmeaue um Berga und Kelbra, ca. 492 km². Als GeoJSON in EPSG:4326 exportiert. | `Untersuchungsgebiet/untersuchungsgebiet_GEE.geojson` |
| EMS-Referenz vom 05.01.2024 | [Copernicus Emergency Management Service · EMSR712](https://mapping.emergency.copernicus.eu/activations/EMSR712/download/) | AOI 10 Berga → Delineation Monitoring 1, Version 3 → **Vector data**. COSMO-SkyMed, 05:00:56 UTC. ZIP vollständig entpacken. | `Validierung/EMSR712_AOI10_DEL_MONIT01_v3/` |
| EMS-Referenz vom 07.01.2024 | [Copernicus Emergency Management Service · EMSR712](https://mapping.emergency.copernicus.eu/activations/EMSR712/download/) | AOI 10 Berga → Delineation Monitoring 3, Version 2 → **Vector data**. COSMO-SkyMed, 05:06:59 UTC. ZIP vollständig entpacken. | `Validierung/EMSR712_AOI10_DEL_MONIT03_v2/` |
| Digitales Geländemodell (DGM1) | [Thüringen · TLBG](https://tlbg-onlineshop.thueringen.de/onlineshop/uebersichten/digitale-gelaendemodelle-dgm) und [Sachsen-Anhalt · LVermGeo](https://geodatenportal.sachsen-anhalt.de/gfds/de/gdp-dgm1.html). Kachelabruf über [hoehendaten.de](https://hoehendaten.de/dienst-quelldaten.html). | Geländehöhen in Metern mit 1 m Rasterweite. Kacheln beider Länder zu einem einbandigen GeoTIFF für das Untersuchungsgebiet zusammenführen. | `Geländemodell/DGM_TH_ST_AOI_1m.tif` |
| Wohnbevölkerung | Statistische Ämter des Bundes und der Länder · [Zensus 2022](https://www.destatis.de/DE/Themen/Gesellschaft-Umwelt/Bevoelkerung/Zensus2022/_inhalt.html) · [Bevölkerungszahlen in Gitterzellen (ZIP)](https://www.destatis.de/static/DE/zensus/gitterdaten/Zensus2022_Bevoelkerungszahl.zip) | Stichtag 15.05.2022. Die CSV für das 100 × 100 m-Gitter in EPSG:3035 entpacken. Verwendet werden Zellmittelpunkt und Einwohnerzahl. | `Zensus2022_Bevoelkerungszahl/Zensus2022_Bevoelkerungszahl_100m-Gitter.csv` |

**Referenzflächen.** Skript 05 verwendet `observedEventA` für die kartierte Überflutung des jeweiligen Termins. `areaOfInterestA`, `imageFootprintA` und `source.dbf` bestimmen die auswertbare Fläche und den Aufnahmezeitpunkt. Die zugehörigen SHP-, SHX-, DBF- und PRJ-Dateien müssen zusammenbleiben.

**Geländemodell.** Für den Kachelabruf werden die Herkunftskennungen `DE-TH` und `DE-ST` verwendet. Vor dem Zusammenfügen sind Koordinatensystem, Höhenbezug, NoData und die Abdeckung entlang der Landesgrenze zu prüfen. Skript 06 übernimmt das fertige Mosaik und interpoliert die Höhen bilinear auf das 10-m-Gitter der B-Masken. Die ursprünglichen Kachelstände, der gemeinsame Höhenbezug und der genaue Bezugsweg des fertigen Mosaiks sind noch anhand der Downloadprotokolle zu bestätigen.

## Daten aus Google Earth Engine

Skript 04 ruft die folgenden Daten direkt in Earth Engine ab. Die Hochwasserkandidaten sind ein eigenes Ergebnis der Verarbeitung und werden unter `output/Hochwasserkandidaten/` gespeichert.

| Datensatz | Earth-Engine-Kennung | Verwendung |
|---|---|---|
| [Copernicus Sentinel-1 GRD](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD) | `COPERNICUS/S1_GRD` | Sentinel-1A, IW, VV, aufsteigende Flugrichtung, relative Bahn 117. Vergleich der Rückstreuung auf einem 10-m-Gitter. |
| [SRTM](https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003) | `USGS/SRTMGL1_003` | Hangneigung für die Geländemaske. |
| [MERIT Hydro](https://developers.google.com/earth-engine/datasets/catalog/MERIT_Hydro_v1_0_1) | `MERIT/Hydro/v1_0_1` | Relative Höhe über dem zugeordneten Entwässerungsniveau (HAND). |
| [JRC Global Surface Water](https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_YearlyHistory) | `JRC/GSW1_4/YearlyHistory` | Variante B schließt die 2021 als dauerhaftes Wasser kartierten Pixel der Klasse 3 aus. |

Den Referenzzustand bildet der zeitliche Median der Aufnahmen vom 02.10., 07.11., 19.11., 01.12. und 13.12.2023. Die vier Ereignistermine werden einzeln mit dieser Referenz verglichen.

| Aufnahme | 25.12.2023 | 06.01.2024 | 18.01.2024 | 30.01.2024 |
|---|---:|---:|---:|---:|
| Absoluter Orbit | 51814 | 51989 | 52164 | 52339 |

## Ausführung

Python 3.12 und eine aktivierte virtuelle Umgebung verwenden. Die Befehle im Hauptverzeichnis des Projekts ausführen.

```bash
python -m pip install -r requirements.txt
python -m pip check
```

Für Skript 04 ist ein für [Earth Engine registriertes Google-Cloud-Projekt](https://developers.google.com/earth-engine/guides/auth) erforderlich. Die Projekt-ID steht in `EE_PROJECT`. Bei der ersten Ausführung erfolgt die Anmeldung über den Browser. Zugangsdaten bleiben lokal.

```bash
python src/04_helmeaue_hochwasserkandidaten.py
python src/05_helmeaue_validierung.py
python src/06_helmeaue_wassertiefe.py --pruefen
python src/06_helmeaue_wassertiefe.py
python src/09_helmeaue_bevoelkerung.py
```

| Skript | Verarbeitung | Wichtigste Ausgaben unter `output/` |
|---|---|---|
| [04](src/04_helmeaue_hochwasserkandidaten.py) | Änderungsanalyse in Anlehnung an [Clement et al.](https://doi.org/10.1111/jfr3.12303) mit gemeinsamer Otsu-Wasserschwelle, Geländefilter und JRC-Maske. | `Hochwasserkandidaten/` mit vier `*_B.tif`, Vergleichskarten, Diagnostik, Häufigkeit und `zeitreihe.csv` |
| [05](src/05_helmeaue_validierung.py) | Vergleich der B-Maske vom 06.01.2024 um 17:08:38 UTC mit beiden EMS-Terminen auf den gemeinsam auswertbaren Flächen. | `Validierung/` mit `kennzahlen.csv`, Vergleichskarten und Protokoll |
| [06](src/06_helmeaue_wassertiefe.py) | Wassertiefenschätzung für alle vier Termine mit [FLEXTH](https://doi.org/10.5194/nhess-24-2817-2024), Methode A, inverse Distanzgewichtung. | `Wassertiefe/` mit `wassertiefe_FLEXTH_m.tif`, `tiefen_status.tif` und `kennzahlen_termine.csv` |
| [09](src/09_helmeaue_bevoelkerung.py) | Flächengewichtete Verschneidung mit dem Zensusgitter, Auswertung nach Tiefenklassen und Entfernung. | `Bevoelkerung/` mit `*_kennzahlen_termine.csv`, GeoJSON, GeoTIFFs, Karten und Diagrammen |

Sind die vier B-Masken aus demselben Lauf bereits vorhanden, können sie direkt unter `output/Hochwasserkandidaten/` abgelegt werden. Das gilt, solange dort kein `letzter_lauf.txt` auf einen anderen Lauf verweist. Dann genügt der Einstieg bei Skript 05. Bei neuen lokalen Läufen nutzen 05 und 06 den Verweis aus 04. Skript 09 verwendet den letzten vollständigen Lauf aus 06 und die dazugehörigen B-Masken.

## Interpretation

- Die B-Maske unterscheidet Kandidaten (1), ausgewertete Pixel ohne Treffer (0) und ausgeschlossene oder unbeobachtete Pixel (255).
- Die EMS-Aufnahmen liegen rund 36 Stunden vor und 12 Stunden nach der Sentinel-1-Aufnahme. Unterschiede können auch durch die zeitliche Entwicklung des Hochwassers entstehen. Die Validierung prüft die Flächenausdehnung am 06.01. und lässt keine direkte Aussage über die Genauigkeit der Wassertiefen zu.
- Die geschätzte Exposition je Zensuszelle entspricht der Einwohnerzahl multipliziert mit dem Anteil der Kandidatenfläche an 10.000 m². Die Rechnung setzt eine gleichmäßige Verteilung innerhalb der Zelle voraus. Sie beschreibt die potenziell exponierte Wohnbevölkerung. Tatsächliche Anwesenheit und Schäden bleiben unbekannt.
