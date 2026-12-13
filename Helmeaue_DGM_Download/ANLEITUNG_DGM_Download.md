# DGM für die Helmeaue: Download anhand einer GeoJSON-Grenze

Das Paket enthält ein eigenständiges Python-Skript für VS Code. Es liest das Untersuchungsgebiet ein, bestimmt die benötigten 1 × 1-km-Kacheln, ruft die Höhenwerte über die API von hoehendaten.de ab und erstellt ein zugeschnittenes Höhenraster. Standardmäßig werden nur die gelieferten Thüringer Anteile gespeichert. Das bereits vorhandene Sachsen-Anhalt-DGM kann anschließend in QGIS ergänzt werden.

Du brauchst dafür kein Earth Engine und keinen Google-Cloud-Schlüssel. Die vorhandenen Hochwasser- und Validierungsskripte werden nicht verändert. Das Ergebnis enthält Geländehöhen in Metern, noch keine Wassertiefen.

## 1. Dateien im Projekt ablegen

Entpacke das ZIP. Lege diese drei Dateien in deinen vorhandenen Ordner `VSC_Skripte`:

- `04_dgm_thueringen_download.py`
- `requirements_dgm_download.txt`
- `ANLEITUNG_DGM_Download.md`

Im Paket liegen zusätzlich der Testbericht und synthetische Tests. Diese sind für den normalen Start nicht erforderlich.

Öffne in VS Code den Projektordner:

`D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte`

Die folgenden Terminalbefehle setzen voraus, dass du in diesem Ordner arbeitest und dort deine `.venv` liegt. Wenn du das Paket in einen anderen Ordner legst, passe die Dateipfade entsprechend an.

## 2. Untersuchungsgebietsgrenze vorbereiten

Verwende die vorhandene Polygon-Grenze deiner Hochwasseranalyse. Falls deine bisherige GEE-GeoJSON bereits korrekt in EPSG:4326 vorliegt, kannst du sie direkt verwenden.

Andernfalls exportierst du in QGIS den Untersuchungsgebiets-Layer:

1. Rechtsklick auf den Polygonlayer → Exportieren → Objekte speichern als …
2. Format: GeoJSON.
3. Koordinatenreferenzsystem: EPSG:4326 – WGS 84.
4. Beispieldatei: `Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson`.

Nimm die vollständige Untersuchungsgebietsgrenze, nicht nur die Hochwasserkandidaten. Mehrere Polygonobjekte und Löcher sind möglich. Eine Geometrie muss gültig sein. Ungültige Geometrien in QGIS zunächst prüfen und korrigieren.

Die Datei wird nur lokal gelesen. Das Programm übermittelt dem Dienst die Koordinaten der benötigten Kacheln, nicht deine GeoJSON-Datei.

## 3. Python-Umgebung verwenden

Nutze deine vorhandene funktionierende Python-Umgebung. Python 3.11 oder 3.12 ist eine geeignete Wahl; ein Wechsel auf die neueste Python-Version ist nicht erforderlich.

Öffne in VS Code ein Terminal. Mit diesem Befehl kontrollierst du den Interpreter:

```powershell
.\.venv\Scripts\python.exe --version
```

Installiere die drei benötigten Pakete:

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements_dgm_download.txt
```

Die direkte Verwendung des Interpreters funktioniert auch ohne Aktivierung der virtuellen Umgebung. Eine Änderung der PowerShell-Ausführungsrichtlinie ist dafür nicht nötig.

Falls es in diesem Projekt noch keine `.venv` gibt, lege sie einmal an:

```powershell
py -3.12 -m venv .venv
```

Dieser Befehl setzt voraus, dass Python 3.12 installiert ist. Eine vorhandene funktionierende `.venv` musst du nicht neu erstellen.

## 4. Einstellungen oben im Skript anpassen

Die wichtigsten Zeilen stehen unter `Meine Einstellungen`:

```python
PROJEKT = Path(__file__).resolve().parent
AOI_DATEI = PROJEKT / "Inputs/Untersuchungsgebiet/untersuchungsgebiet_GEE.geojson"
AOI_KBS = "EPSG:4326"
LAND = "DE-TH"
AUSGABE = PROJEKT / "Inputs/Hoehenmodell/Download_DGM"
```

**AOI_DATEI:** Muss auf deine tatsächliche Datei zeigen. Alternativ ist ein absoluter Windows-Pfad möglich, beispielsweise:

```python
AOI_DATEI = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
```

**AOI_KBS:** Muss den tatsächlichen Koordinaten der Datei entsprechen. Für den oben beschriebenen Export bleibt `EPSG:4326` stehen. Liegt deine GeoJSON tatsächlich in EPSG:25832 vor, verwende stattdessen `AOI_KBS = "EPSG:25832"`. Die Angabe verändert keine fehlerhaft bezeichneten Koordinaten. Das Skript rechnet das Gebiet intern nach EPSG:25832 um.

**LAND:** Für deinen aktuellen Bedarf bleibt `DE-TH` stehen. Weitere Möglichkeiten sind `DE-ST` und `ALLE`. Letzteres speichert alle vom Dienst gelieferten Landesanteile und kann das Untersuchungsgebiet über die Landesgrenze hinweg abdecken. Für jede Auswahl gibt es einen getrennten Ausgabeordner.

**TESTPUNKT_UTM:** Der voreingestellte Punkt liegt bei Heringen/Helme. Der Einzeltest verwendet die nächstgelegene Kachel aus deinem Gebietsplan. Der Punkt begrenzt nicht den Gesamtabruf.

Speichere das Skript mit Strg+S.

## 5. Zuerst eine Kachelplanung erstellen

```powershell
.\.venv\Scripts\python.exe .\04_dgm_thueringen_download.py --plan
```

Auch ein Start ohne Zusatzargument führt ausschließlich die Planung aus. Hier wird noch kein DGM heruntergeladen.

Die Ausgabe nennt Gebietsfläche, Anzahl der erforderlichen Anfragen und Ausgabeordner. Die bisherige Gebietsgröße von rund 492 km² sollte sich ungefähr wiederfinden, sofern du dieselbe Grenze verwendest. Kleine Abweichungen zwischen unterschiedlichen Flächenberechnungen sind möglich.

Unter `Inputs\Hoehenmodell\Download_DGM\DE_TH` entstehen:

| Datei | Inhalt |
|---|---|
| `kachelplan.geojson` | Ausgewählte Kachelpolygone zur Kontrolle in QGIS |
| `kachelplan.csv` | Kachelkennungen und UTM-Koordinaten der Abfragepunkte |
| `planung.json` | Gebietshash, Flächenangabe und Einstellungen |

Lade `kachelplan.geojson` zusammen mit deinem Untersuchungsgebiet in QGIS. Alle Teile des Gebiets müssen von Kacheln abgedeckt sein. Randkacheln dürfen über die Gebietsgrenze hinausreichen; später wird das Ergebnis zugeschnitten.

Wichtig: Die Planung kennt zunächst nur deine Untersuchungsgebietsgrenze, keine zusätzliche Bundeslandgrenze. Deshalb umfasst sie auch Anfragen im Sachsen-Anhalt-Anteil. Die Herkunft der zurückgegebenen Dateien wird erst anhand der API-Antwort ausgewählt. `LAND = "DE-TH"` bedeutet somit: nur Thüringer Dateien speichern, nicht schon vor dem Abruf ausschließlich Thüringer Kacheln erkennen.

## 6. Einen Einzeltest ausführen

```powershell
.\.venv\Scripts\python.exe .\04_dgm_thueringen_download.py --test
```

Der Test fragt eine Kachel aus dem Plan ab. Wenn deine Gebietsgrenze Heringen umfasst, ist dies die zuvor verwendete Testkachel `32_630_5701`. Das Skript prüft unter anderem die Herkunft, Kachelkennung, Projektion, Rasterweite und Lesbarkeit der gelieferten GeoTIFF.

Eine erfolgreiche Datei liegt beispielsweise unter:

`Inputs\Hoehenmodell\Download_DGM\DE_TH\kacheln\DE-TH_32_630_5701.tif`

Der konkrete Dateiname wird von der ausgewählten Kachel bestimmt. Daneben wird eine JSON-Datei mit Metadaten gespeichert. Öffne das TIFF in QGIS. Es sollte ein einzelnes Höhenband und eine Rasterweite von 1 m besitzen; die Werte sind Höhen in Metern.

Der Test erzeugt noch kein Mosaik für dein gesamtes Untersuchungsgebiet. Wenn die Testantwort ausschließlich einen anderen Landesanteil enthält, kann der Abruf erfolgreich sein, ohne dass unter `DE-TH` eine TIFF gespeichert wird. Die gelieferten Quellen stehen im Terminal und im Manifest.

## 7. Vollständigen Download und Mosaikbildung starten

```powershell
.\.venv\Scripts\python.exe .\04_dgm_thueringen_download.py --download
```

Der Ablauf ist:

1. Alle Kacheln des aktuellen Gebietsplans abarbeiten.
2. Bereits vollständig gespeicherte Dateien anhand ihres SHA-256-Hashes prüfen und wiederverwenden.
3. Fehlende Kacheln abfragen und Antworten nach Herkunft filtern.
4. GeoTIFFs und Quellenmetadaten speichern.
5. Bei vollständig abgearbeiteten Anfragen ein gemeinsames Raster erstellen und auf die Gebietsgrenze zuschneiden.

Das Programm verwendet mindestens 3,2 Sekunden Abstand zwischen Anfragestarts. Zusätzlich zählt es gelieferte Kacheln in einem gleitenden Zeitfenster, weil an Landesgrenzen mehrere Dateien zurückkommen können. Wiederholungen und HTTP-429-Antworten werden berücksichtigt.

Bei beispielsweise 500 Anfragen beträgt die reine Mindestzeit bei einer Datei pro Antwort ungefähr 27 Minuten; Übertragungszeiten, Grenzkacheln und Wartezeiten kommen hinzu. Diese Zahl ist ein Rechenbeispiel, keine Laufzeitzusage für dein Gebiet. Öffne nicht gleichzeitig mehrere Downloadinstanzen für denselben Dienst/Ordner.

Du kannst mit Strg+C unterbrechen. Starte später denselben `--download`-Befehl erneut. Erfolgreich gespeicherte Anfragen bleiben erhalten. Antworten ohne Thüringer Anteil werden ebenfalls gemerkt, damit diese Anfragen nicht wiederholt werden. Die Originaldaten werden damit für diesen Arbeitsstand festgehalten. Für eine spätere Aktualisierung vom Anbieter verwende einen neuen Ausgabeordner.

Nach drei aufeinanderfolgenden Fehlern hält das Programm an. Einzelne fehlerhafte Anfragen bleiben im Manifest erkennbar. Solange Anfragen fehlen oder fehlerhaft sind, wird kein vermeintlich vollständiges Gesamtmosaik erstellt.

## 8. Ergebnisse verstehen

Für `LAND = "DE-TH"` liegen die Ergebnisse unter:

`Inputs\Hoehenmodell\Download_DGM\DE_TH`

| Datei/Ordner | Bedeutung |
|---|---|
| `kacheln\*.tif` | Originale Thüringer DGM-Kacheln |
| `kacheln\*.json` | Quelle, Aufnahmezeitraum, Attribution und technische Prüfung je TIFF |
| `download_manifest.json` | Bearbeitungsstand aller Anfragen, Quellen, Dateihashes und Fehler |
| `DGM_DE_TH_AOI_1m.tif` | Zusammengefügtes, auf dein Gebiet zugeschnittenes DGM |
| `DGM_DE_TH_AOI_1m.json` | Statistik und verwendete Quelldateien des Mosaiks |

Die Ausgabe ist ein Einzelband-GeoTIFF in EPSG:25832 mit 1-m-Rasterweite, Höhenwerten in Metern, Float32 und dem NoData-Wert -9999. Die Originalkacheln bleiben erhalten. Die Mosaikbildung arbeitet in Blöcken, sodass nicht das komplette Raster gleichzeitig in den Arbeitsspeicher geladen werden muss.

Bei `DE-TH` bleibt Sachsen-Anhalt in diesem TIFF absichtlich ohne Daten. Eine Abdeckung unter 100 % deiner länderübergreifenden AOI ist daher erwartbar. Die Statistik allein beweist aber nicht, dass der Thüringer Anteil lückenlos vorliegt. Prüfe Kachelgrenzen, Landesgrenze und Aufnahmezeitpunkte in QGIS.

Für eine erneute Mosaikbildung ohne neue API-Anfragen:

```powershell
.\.venv\Scripts\python.exe .\04_dgm_thueringen_download.py --mosaic
```

## 9. Sachsen-Anhalt ergänzen

Du hast bereits ein Sachsen-Anhalt-DGM über WCS. Speichere es als Rohdaten-GeoTIFF, falls bisher nur eine Online-Verbindung vorliegt. Beide DGM sollten denselben Lage- und Höhenbezug haben. EPSG:25832 beschreibt den Lagebezug; der Höhenbezug ist separat in den Quellenmetadaten zu prüfen.

In QGIS:

1. Beide lokalen DGM-Raster laden.
2. Raster → Sonstiges → Virtuelles Raster generieren.
3. Als Eingaben das Thüringer Ergebnis und das Sachsen-Anhalt-DGM wählen.
4. „Jede Eingabedatei in ein separates Band legen“ deaktivieren.
5. Bei zwei DGM1-Rastern die 1-m-Auflösung beibehalten.
6. Anschließend Raster → Extraktion → Raster auf Layermaske zuschneiden.
7. Das gemeinsame virtuelle Raster als Eingabe und das Untersuchungsgebiets-Polygon als Maske wählen.
8. Als GeoTIFF mit einem Höhenband, Float32, EPSG:25832 und NoData -9999 speichern, beispielsweise `DGM_Helmeaue_AOI.tif`.

NoData darf den anderen Landesdatensatz nicht mit falschen Nullhöhen überdecken. Es wird nicht mit einer Schummerungsdarstellung oder einem Bildschirmfoto gerechnet. Prüfe an der Landesgrenze, ob tatsächliche Lücken oder unplausible Höhensprünge bestehen. Solche Lücken nicht pauschal interpolieren.

Alternativ kannst du `LAND = "ALLE"` verwenden, wenn beide Landesanteile über denselben API-Dienst bezogen werden sollen. Dies führt im getrennten Ausgabeordner zu einem neuen Abruf und verwendet die bereits vorhandenen WCS-Dateien nicht automatisch.

## 10. Das DGM in der Wassertiefenberechnung verwenden

Trage das zusammengefügte DGM im vorhandenen Tiefenskript ein:

```python
HOEHENMODELL_TIF = PROJEKT / "Inputs/Hoehenmodell/DGM_Helmeaue_AOI.tif"
HOEHENMODELL_TYP = "DTM"
```

Passe den Dateinamen an deinen tatsächlichen Speicherort an. Das bestehende Tiefenskript richtet das Höhenmodell am Raster der B-Maske aus. Das Downloadskript selbst reduziert das DGM nicht auf 10 m. Für eine vollständige Auswertung über beide Länder muss auch das verwendete DGM beide Anteile abdecken.

Dokumentiere Quelle, Aufnahmejahr, Rasterweite und Höhenbezug. Ein aktueller DGM-Download kann Daten nach dem Hochwasser 2023/24 enthalten. Das Aufnahmejahr in `Actuality` ist deshalb relevant: Spätere Änderungen an Gelände, Deichen oder Infrastruktur können die Rekonstruktion beeinflussen. Die API hat im dokumentierten Aufruf keine Auswahl eines gewünschten Aufnahmejahres.

Eine vollständige Höhendatei ersetzt weder die Validierung deiner Hochwasserflächen noch die Prüfung der daraus geschätzten Wassertiefen.

## Häufige Probleme

| Meldung / Beobachtung | Vorgehen |
|---|---|
| GeoJSON fehlt | Tatsächlichen Pfad in `AOI_DATEI` kontrollieren; Datei nicht nur als QGIS-Projekt speichern. |
| Koordinaten passen nicht / Gebiet unerwartet groß | Tatsächliches Quell-KBS prüfen; am einfachsten GeoJSON neu in EPSG:4326 exportieren. |
| ModuleNotFoundError | Installation mit genau demselben `.venv`-Interpreter ausführen, mit dem das Skript gestartet wird. |
| PROJ-Datenbank aus PostgreSQL | Das Skript bevorzugt vor den Geo-Imports Rasterios eigene Datenbank. Wenn die Meldung bleibt: `PROJ_DATA`/`PROJ_LIB` der VS-Code-Startumgebung prüfen; keine fremde proj.db in die venv kopieren. |
| HTTP 429 | Die vorgegebene Wartezeit abwarten; keine zweite Instanz starten. |
| Verbindung zu Port 14444 scheitert | Netzwerk/Firewall prüfen. Der Anbieter verwendet HTTPS auf Port 14444. TLS-Prüfung nicht deaktivieren. |
| Drei Fehler nacheinander | Fehlertext im Manifest ansehen, Erreichbarkeit prüfen, später denselben Befehl fortsetzen. |
| 0 TIFFs bei einer erfolgreichen Anfrage | Antwort kam aus einem anderen Bundesland; bei DE-TH wird diese nicht gespeichert. |
| Landesanteil fehlt im Mosaik | Bei DE-TH ist der ST-Anteil erwartbar NoData; mit deinem ST-Raster ergänzen. |
| Einzelne Kacheln fehlen trotz fertiger Anfrage-Liste | Quellenmetadaten und gültige Pixel prüfen; ein erfolgreicher API-Abruf ist keine garantierte Vollständigkeitsprüfung des Anbieterbestands. |

## Quellen und Prüfstand

- API-Format: https://hoehendaten.de/api-rawtifrequest.html
- Dienst und Abruflimits: https://hoehendaten.de/api-allgemein.html
- Angaben zu Datenherkunft und Höhenbezug: https://hoehendaten.de/
- Rastermosaike: https://rasterio.readthedocs.io/en/stable/api/rasterio.merge.html
- QGIS-Rasterexport: https://docs.qgis.org/3.40/en/docs/user_manual/managing_data_source/create_layers.html
- QGIS-Mosaik: https://docs.qgis.org/3.40/en/docs/user_manual/processing_algs/gdal/rastermiscellaneous.html
- QGIS-Zuschnitt: https://docs.qgis.org/3.40/en/docs/user_manual/processing_algs/gdal/rasterextraction.html

Stand: 08.12.2026. Das Skript wurde für diesen Arbeitsablauf geschrieben; es ist keine Software des Datenanbieters. Zehn synthetische Tests prüfen unter anderem Randkacheln, die Koordinatentransformation (einschließlich QGIS-CRS84), Herkunftsfilter, Fortsetzung, Abruflimit sowie NoData und Höhenwerte beim Mosaik. Zusätzlich wurde der vollständige Ablauf mit einem 0,64-km²-Testpolygon bei Heringen erfolgreich ausgeführt: Der Dienst lieferte die Kachel `32_630_5701`, Herkunft DE-TH, Aufnahmezeitraum 2022-03, 1-m-Raster, EPSG:25832. Download, Lesen, Zusammenfügen und Zuschneiden wurden geprüft. Der separate Bericht `TESTSTATUS.json` dokumentiert dies. Deine konkrete Untersuchungsgebietsdatei lag bei diesen Tests nicht vor; ein vollständiger Abruf für die gesamte Helmeaue wurde nicht durchgeführt.

Tests im Projektordner ausführen:

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```
