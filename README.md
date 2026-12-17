# Winterhochwasser 2023/24 in der Helmeaue

GEO402 · Universität Jena · Wintersemester 2026/27

Welche Flächen zeigen an vier Sentinel-1-Terminen Hinweise auf Überflutung, welche Tiefen ergeben sich aus dem Gelände und wie viele Menschen wohnen schätzungsweise auf den erkannten Flächen?

Dieses Paket ergänzt das bestehende Projekt um die Schritte 06 und 09, einen Kontrollvergleich und einen nachrechenbaren Posterbefund. Für das vollständige Projekt kommen die vorhandenen Skripte 04 und 05 dazu. Die private Kursvorlage und die .gitignore des Kurses für die Abgabe übernehmen. [Umzug und Einstellungen für 04 und 05](docs/Umzug.md).

## Einen Befund nachrechnen

Mit Python und Matplotlib im Projektordner `python beispiel/reproduzieren.py` ausführen. Die Ausgabe liegt in `Output/Postercheck/`. Die Abbildung `exposition.png` mit der unten gespeicherten Referenz vergleichen. Die Zahlen werden automatisch geprüft und als `befund.csv` ausgegeben.

![Exposition nach Anteil der Hochwasserkandidaten je Zelle](beispiel/referenz.png)

Am 06.01.2024 ergeben sich **33,85 potenziell exponierte Personen**. Zwei Wohnzellen mit mindestens 25 % Kandidatenfläche tragen zusammen 13,81 Personen zur Schätzung bei. Die 70 Zellen unter 5 % tragen 13,05 bei. Damit lohnt sich die Prüfung der beiden großen Beiträge in QGIS.

Die Eingabe enthält die 79 Zeilen mit Überlagerung über 0,01 m² aus der früheren Zensusauswertung vom 13.12.2026. Zellkennungen und Koordinaten wurden entfernt. Pro Zelle gilt Einwohnerzahl × Kandidatenfläche / 10.000 m². Die Summe wird erst am Schluss gerundet. Das Beispiel prüft die Rechnung ab der Schnittflächentabelle. Die Wassertiefe unterteilt die Exposition nach Tiefenklassen und verändert die Gesamtsumme nicht. Grundlage sind der Zensus 2022 der Statistischen Ämter des Bundes und der Länder und bearbeitete Copernicus-Sentinel-Daten 2023/24.

## Projektaufbau und Reihenfolge

| Schritt | Aufgabe | Ergebnis |
| --- | --- | --- |
| 04 | VV-Aufnahmen derselben Spur mit dem Vorzustand vergleichen | Vier B-Masken und Fläche in km² |
| 05 | B vom 06.01. einzeln mit EMS vom 05. und 07.01. vergleichen | IoU, Precision, Recall, F1 und Vergleichskarten |
| 06 | Geländehöhen und B-Maske je Termin mit FLEXTH A verbinden | Wassertiefe in m und Tiefenstatus |
| 09 | Kandidaten und Tiefe mit dem Zensusgitter verschneiden | Exposition in Personen, Tiefenklassen und Distanzzonen |

Pro Schritt genügt eine aktive Version unter `src/`. 05 prüft die Flächen. 06 liest ausschließlich die B-Masken und das DGM samt optionalen Metadaten. 09 liest den letzten vollständigen Lauf von 06 sowie B-Masken, Untersuchungsgebiet und Zensus.

## Einrichtung

Aus dem Projektordner starten, z. B. aus `VSC_Skripte`. Die bestehende Umgebung mit funktionierendem FLEXTH ist der einfachste Einstieg. In einer frischen Umgebung mit Python 3.12 lassen sich die getesteten direkten Paketversionen für 06 und 09 installieren.

```bash
python -m pip install -r requirements.txt
python src/06_helmeaue_wassertiefe.py --pruefen
python src/06_helmeaue_wassertiefe.py
python src/09_helmeaue_bevoelkerung.py
```

Die Versionsliste betrifft 06, 09 und das Beispiel. Für die Vollabgabe auch die Umgebung von 04 und 05 inklusive Earth Engine, pyproj und pyshp dokumentieren. Im produktiven Lauf die verwendeten Versionen erfassen, z. B. mit `python -m pip freeze`. Ausgabe vor dem Commit auf lokale Pfade und Zugangsdaten prüfen. Die lokale Umgebung selbst bleibt außerhalb von Git.

### Eingaben und Ausgaben

- 06 liest `Inputs/Geländemodell/DGM_TH_ST_AOI_1m.tif` und die vier GeoTIFFs mit Endung `_B.tif` aus `Output/22.11.26_fin/`. Die Dateien bleiben dort. Bei einem neuen GEE-Export nur einen vollständigen Satz aus demselben Lauf in diesen Ordner legen. Andere Varianten und .aux.xml werden ignoriert. Zur Prüfung benötigt 06 alle vier B-Masken.
- 06 schreibt `Output/Wassertiefe/<Lauf>/<Datum>/`. Die vier Termine sind 25.12.2023 sowie 06., 18. und 30.01.2024. Im gemeinsamen Laufordner liegt `kennzahlen_termine.csv`. Die Datei `letzter_lauf.txt` wird erst nach vier erfolgreichen Berechnungen aktualisiert. Nach einem Abbruch bleibt ein älterer erfolgreicher Lauf ausgewählt. Für das Poster die Laufkennung in 09 unter `LAUF` festlegen.
- 09 liest außerdem die Gebietsgrenze in EPSG:4326 und die 100-m-Zensus-CSV in EPSG:3035. Alle Dateinamen stehen im [Datenverzeichnis](docs/Daten.csv). Für Windows und Linux sind die Pfade relativ zum Ort von `src/`.
- 09 schreibt nach `Output/Bevoelkerung/`. Einstieg über `*_kennzahlen_termine.csv`. Für QGIS die TIFs zusammen mit ihren gleichnamigen QML-Dateien belassen. Vortragskarten werden je Datum auch als PDF ausgegeben.
- Für kürzere Läufe in 09 lassen sich `VORTRAG`, `GRAFIKEN`, `QGIS_RASTER` und `NAEHE` einzeln abschalten.

### Umstieg vom alten FLEXTH-Ordner

Die beiden neuen Skripte benötigen den alten Ordner nicht. Vor dem Aufräumen das bisherige Paket inklusive Ergebnisse, Lizenz, Notice und geänderter Quellfassung separat sichern. Der optionale Test `python tests/vergleich_januar.py` verwendet genau den alten Lauf vom 06.01. und den letzten vollständigen neuen Lauf.

Er prüft die SHA-256-Werte beider Eingaben, Rastergitter, NoData, exakte Statuswerte und maximale Tiefenabweichung bis 0,0001 m. Bei Abweichungen die alte Fassung behalten. Alle weiteren Aufnahmen haben jeweils eigene Ergebnisse. Der Test prüft die Software. Die physikalische Genauigkeit der Tiefen bleibt offen.

## Methodik und Grenzen

- **Flutfläche.** Fünf Voraufnahmen, räumlicher Medianfilter, Änderung und niedrige Rückstreuung in Anlehnung an [Clement et al.](https://doi.org/10.1111/jfr3.12303). B schließt Dauerwasser gemäß JRC 2021 aus. Fehlende Beobachtungen bleiben unbekannt.
- **Flächenprüfung.** Auf 251,4032 km² gemeinsamer Auswertefläche lag die IoU gegenüber MONIT03 bei 59,23 % und gegenüber MONIT01 bei 61,68 %. Der Zeitversatz beträgt etwa +12 bzw. −36 Stunden. Die Kennzahlen gelten nur für die B-Maske vom 06.01.
- **Wassertiefe.** [Betterle und Salamon (2024)](https://doi.org/10.5194/nhess-24-2817-2024), FLEXTH A mit inverser Distanzgewichtung. Das 1-m-DGM wird bilinear auf das 10-m-Gitter übertragen. Kandidaten werden für die Randsuche intern morphologisch geschlossen. Keine topografische Ausweitung. Die ausgewiesene Tiefe bleibt auf ursprüngliche Kandidaten beschränkt. Keine Gewässerbathymetrie. Das lokale Raster wird als DGM in Metern behandelt. Quelle, Datenstand und gemeinsamer Höhenbezug der Landesteile sind vor der Abgabe zu belegen.
- **Unsicherheit.** Weniger als zehn geeignete Randpunkte führen zur Ersatzschätzung aus dem 98. Perzentil der Innenhöhen. 10 cm werden zur positiven Rohtiefe addiert, bei nichtpositiver Rohtiefe als Mindestwert gesetzt. In `tiefen_status.tif` bedeutet 1 randgestützt, 2 Ersatz, 3 Mindestwert, 4 beides, 5 fehlende Höhe, 6 fehlende Schätzung, 0 kein Kandidat, 255 unbekannt. Die Summen für Ersatz und Mindestwert überlappen bei Status 4. Für den gemeinsamen Anteil die Spalte `ersatz_oder_mindestwert_km2` verwenden. Der EMS-Flächenvergleich prüft keine Tiefen.
- **Bevölkerung.** Gleichverteilung innerhalb der Zensuszelle, flächengewichtete Auswertung der angeschnittenen Rasterpixel. Für Zeitvergleiche `exponiert_gemeinsam_p` verwenden. Die räumliche Vereinigung zählt denselben Teil einer Zelle nur einmal. Die vier Momentaufnahmen belegen weder die Flutdauer noch anwesende Personen oder tatsächlichen Schaden.
- **Nähe.** 09 trennt Kandidaten, über 0 bis 50 m, über 50 bis 100 m und über 100 m. Die Entfernung misst die Luftlinie zwischen den Mittelpunkten von 10-m-Pixeln. Es zählen erkannte Kandidaten innerhalb des Rasters. Unbeobachtete Flächen und der Gebietsrand können weitere Treffer verbergen. Nur auswertbare Bereiche außerhalb der Kandidaten gehen in die drei Distanzspalten ein. Die Personen in diesen Zonen sind keine zusätzlich direkt Exponierten. Erreichbarkeit verlangt separate Netzdaten.

## Quellen, Anpassungen und Abgabe

06 ist eine bearbeitete, auf Methode A reduzierte Fassung von [FLEXTH](https://code.europa.eu/floods/floods-river/flexth), Copyright (C) 2023 European Union, [EUPL-1.2](https://eupl.eu/1.2/en/). [Quellstand und Prüfsummen](docs/FLEXTH_quelle.json) beziehen sich auf die bisherige Vorlage samt Diagnostik. Die neue Fassung führt die Berechnung im Speicher aus und verarbeitet die IDW-Abfragen blockweise. Der separate GEE-Testexport, Methode B, Ausweitung, Roh- und Arbeitsdateien, teilflaechen.csv und der alte Textbericht entfallen. Vor Weitergabe Lizenz und Hinweise aus dem bisherigen Originalordner übernehmen.

Für die endgültige Abgabe die Kursvorlage ergänzen, die genehmigte Datenablage, Zugriffs- und Nachladeschritte sowie die vollständigen Quellenangaben im Datenverzeichnis festhalten. Pro Posterabbildung Eingaben, Befehl, Ergebnisdatei, Kennzahl, erwarteten Wert und Test aus einem frischen Klon dokumentieren. Git-Commit und Umgebung festhalten. Die private Freigabe und Übermittlung des Links erfolgen gemäß Kursanleitung.
