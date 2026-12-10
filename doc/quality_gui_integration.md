> **2.0.0 update:** this page describes the retained schema-3 GUI contract.
> New integrations should use [schema 4](quality_general.md): the same control
> structure for tracer, age, chlorine and user-defined species. Use `equilibrium`
> for direct stationary quality, `eps` for time-varying hydraulics, or `steady`
> for finite-time quality under frozen hydraulics. Pipe-grid adaptation is on
> by default. See `examples/quality/multispecies/*-equilibrium.json`.

# Quality modulok – GUI integrációs specifikáció

Ez a leírás a **Tracer**, **Residence time**, **Chlorine** menüpontokhoz készült.
A hálózat már be van olvasva a GUI-ba. Nem kell új fájlválasztót kérni: a backend
az aktuális modell INP-pillanatképét adja át a STACI-nak. Ha a GUI-ban szerkesztették
a modellt, a pillanatkép tartalmazza ezeket a módosításokat is.

A három menüpont ugyanazt a `staci --quality` parancsot használja, schema 3 JSON-nal.
Nem külön futtatható programok. Előzetes hidraulikai futtatás vagy annak eredményfájlja
nem szükséges: a quality parancs kiszámítja a szükséges hidraulikát. A meglévő,
GUI-ban megnyitott hidraulikai eredményt ez az interfész nem veszi át.

## 1. Közös felület és működés

| Felületi elem | Típus / értékek | JSON és viselkedés |
| --- | --- | --- |
| Aktuális modell | Csak olvasható modellnév | Backend állítja az `inp_name` értékét |
| Számítási mód | Legördülő: **Steady**, **EPS**; javasolt alapérték Steady | `mode`: `steady` / `eps` |
| Szimuláció vége | Numerikus időmező, csak EPS-ben | `tmax_s`: egész másodperc, 0…2147483647 |
| Időlépés | Numerikus időmező, csak EPS-ben | `dt_s`: egész másodperc, 1…2147483647; javasolt 60 s |
| INP hidraulikai időtartama | Csak olvasható, EPS-ben | INP `[TIMES] DURATION`, tájékoztatás |
| Futtatás | Gomb | Validálás, JSON mentése, folyamat indítása |
| Futási állapot | Státusz és figyelmeztetéslista | Folyamatkilépés és strukturált diagnosztika alapján |

A felület megengedhet óra/perc/másodperc egységválasztót, de a JSON-ba mindig
**egész másodperc**, JSON-szám kerüljön. Ne kerekítsen csendben tört másodpercet.
Az EPS végidő a szimuláció kezdetétől számított idő, nem naptári dátum.
Javasolt kezdőérték: INP DURATION, ha pozitív; különben 3600 s. Ezek GUI-javaslatok,
a motor mindkét EPS mezőt kötelezően kéri. A 0 végidő megengedett kezdeti állapot.
`dt_s > tmax_s` önmagában nem hiba; a végidőn akkor is van eredmény.

Steady-re váltáskor a két időmező tűnjön el, és **maradjon ki a JSON-ból**.
A motor a nem odaillő kulcsokat akkor is elutasítja, ha null vagy nulla az értékük.
A menüpont határozza meg a `case_type` értékét; ezt ne kérjük külön a felhasználótól.
`schema_version: 3`, `inp_name` és `output_folder` backendmezők, nem űrlapmezők.

Steady a kezdeti hidraulikai állapothoz közvetlen egyensúlyi számítást végez,
nem időléptetéssel vár a beállásra. EPS-ben a `dt_s` a quality maximális lépése és
az eredménymentési időköz; belső lépések kisebbek is lehetnek.

Ha `tmax_s > DURATION`, jelenjen meg ez az információ:
„A hidraulikai időtartam után a számítás az utolsó hidraulikai állapotot tartja.”
Ez megengedett működés, ne legyen validációs hiba. A motor pontosan DURATION-nél
megoldja az állapotot, majd a nyomásokat, áramlásokat, fogyasztásokat és ágállapotokat
tartja. Későbbi hidraulikai vezérlések nem futnak; a klórforrások időmintái folytatódnak.
Nulla INP DURATION esetén az egész quality EPS egyetlen hidraulikai állapotot használ.
Ha a tartott áramlás miatt egy tartály elérné a térfogathatárát, részleges eredménnyel
leállhat a futás. A GUI ne mutassa ezt teljes sikernek.

## 2. Tracer

| Mező | Felületi elem | JSON / validáció |
| --- | --- | --- |
| Tracer indulási helye | Kereshető csomópont-legördülő; opcionális térképi kiválasztás | `source_node`: egy létező csomópont pontos ID-ja, string |

A lista tartalmazzon **junction, reservoir és tank** elemeket, de ágakat ne.
Jelenítse meg az ID-t és az elemtípust; az ID kis-/nagybetűit és esetleges kezdő
nulláit őrizze meg. Nincs önkényes alapértelmezett forrás: kötelező kiválasztani egyet.

Steady-ben ez az egyetlen modellspecifikus adat. EPS-ben ehhez jön a két közös időmező.
Nincs koncentráció-, reakció-, injektálási időtartam- vagy impulzusmező.
A forrás folyamatosan 100% jelölt vizet jelent; más kezdeti víz jelöletlen.
Forrásként kijelölt tank kezdeti vize is 100%. Az eredmény **a megjelölt víz aránya %**.

## 3. Residence time

Nincs modellspecifikus bemeneti mező. Steady-ben csak a számítási módot kell választani,
EPS-ben a két időmezőt kell kitölteni. A `case_type` értéke **`water_age`**,
nem `time` vagy `residence_time`. `source_node` soha ne kerüljön ebbe a JSON-ba.

Friss belépő víz kora nulla; schema 3 EPS-ben a kezdeti tárolt víz kora is nulla,
az INP kezdeti quality értékei nem határozzák meg. Ez átlagos vízkor, nem egy
kiválasztott csomóponttól mért utazási idő. Az eredmény másodperc; órás kijelzéshez
3600-zal osztandó. Vízcsere nélküli részen steady-ben nincs véges vízkor: null/NaN,
`unbounded_age` státusz. EPS-ben a tárolt víz tovább öregszik.

## 4. Chlorine

A reakciómodell jelenleg elsőrendű; reakciórendre vagy biofilmmodellre ne legyen
választó. Mindkét számítási módban az alábbi mezők szükségesek.

| Mező | Felületi elem | JSON / szabály |
| --- | --- | --- |
| Bulk coefficient [1/day] | Előjeles numerikus mező, kötelező | `bulk_decay_per_day`, véges szám |
| Wall coefficient [m/day] | Előjeles numerikus mező, kötelező | `wall_decay_m_per_day`, véges szám |
| Kezdeti koncentráció kezelése | Legördülő: **INP értékei** / **Egységes érték**; alapérték INP | INP esetén a kulcs kimarad |
| Egységes kezdeti koncentráció [mg/L] | Csak egységes értéknél, kötelező, ≥0 | `initial_concentration_mg_l` |
| Klórforrások kezelése | Legördülő: **INP forrásai** / **Egyedi lista** / **Nincs forrás**; alapérték INP | INP: `sources` kimarad; egyedi: tömb; nincs: `sources: []` |

A koefficiensek **negatív értéke bomlás, pozitív értéke növekedés, nulla kikapcsolás**.
Ne használjunk abszolútértéket és ne fordítsunk előjelet. A JSON falreakció-egysége
mindig m/day, US INP esetén is. A két kötelező JSON-koefficiens felülírja az INP
bulk/wall/tank reakcióit és reakciórendjeit; a tank bulk együtthatója is a bulk mező.

A GUI a mezőket kérje be kötelezően; csak akkor töltse ki INP-adatból, ha a globális
érték és egysége egyértelmű. Egyedi csőreakciókat ne mosson össze észrevétlenül egy
globális számmá. A minták -0.5/day és -0.001 m/day értékei demonstrációs adatok,
nem általánosan ajánlott hálózati paraméterek. Az örökölt kezdeti koncentráció és
forráslista a futtatás előtt legyen megtekinthető, hogy a nulla klórbevitel is látszódjon.

### Egyedi forráslista

Szerkeszthető táblázat, sor hozzáadásával/törlésével:

| Oszlop | Beviteli elem | JSON |
| --- | --- | --- |
| Csomópont | Kereshető lista az összes junction/reservoir/tank ID-val | `node_id` |
| Forrástípus | Legördülő az alábbi értékekkel | `type` |
| Erősség | Véges, nemnegatív szám; egység a típustól függ | `strength` |
| Időminta | Legördülő: Nincs + INP pattern ID-k | `pattern_id`; Nincs esetén kulcs nélkül |

| Típus | Jelentés | Erősség egysége | Mód |
| --- | --- | --- | --- |
| `CONCEN` | A kívülről belépő víz koncentrációja, pl. reservoir betáplálás | mg/L | Steady, EPS |
| `MASS` | Hozzáadott anyag tömegárama | mg/min | Steady, EPS |
| `FLOWPACED` | Áramlással arányos adagolás, hozzáadott koncentráció | mg/L | Steady, EPS |
| `SETPOINT` | Koncentráció-célértékhez szükséges adagolás | mg/L | Csak EPS |

Egy csomópont egy sorban szerepelhet. Pattern csak létező, nemnegatív értékű INP
minta lehet. A kiválasztott mintát ne másoljuk át a JSON-ba, csak az ID-ját.
A `CONCEN` nem hoz létre vízbetáplálást, és nem rögzíti egy tetszőleges fogyasztási
csomópont koncentrációját. Steady a forrásminták időnullabeli értékét használja.
EPS-ről steady-re váltáskor SETPOINT-sor esetén kérjünk javítást; ne alakítsuk át csendben.
Egyedi lista a teljes INP forráslistát lecseréli, nem hozzáfűzés.

A klóreredmény **kg/m³**, mg/L megjelenítéshez **1000-rel szorzandó**.
Pozitív együttható engedélyezett, de nem minden hálózaton létezik stabil steady
megoldás; ezt a motor hibaként jelzi. A jelenlegi tartálykezelés MIXED modellre
korlátozott. Steady-ben a kezdeti tanktérfogat rögzített, EPS-ben változhat.

## 5. Fájlok és pontos indítás

A mellékelt [mintakönyvtár](../examples/gui-quality/README.md) hat JSON-t és egy kicsi,
futtatható `network.inp` teszthálózatot tartalmaz. Éles használatban a backend a már
betöltött modellből készít ugyanilyen INP-pillanatképet; az R1 mintaazonosítót a
GUI-ban kiválasztott létező ID-ra cseréli.

Minden új futásnak külön munkakönyvtár és kimeneti könyvtár kell:

```text
jobs/<job-id>/
  network.inp             aktuális modell pillanatképe
  control.json            az adott menüpont és mód beállításai
  diagnostics.jsonl       STACI strukturált diagnosztika
  stdout.log              backend által mentett konzolkimenet
  stderr.log              backend által mentett hibakimenet
  results/                output_folder; a motor létrehozza
```

A backend írja például `inp_name: "network.inp"`, `output_folder: "results"`.
Mindkettő **a JSON fájl könyvtárához képest** értendő. Abszolút útvonal is használható.
A diagnostics útvonalát adjuk át abszolútan. Ne kérjük a felhasználótól a szerver
fájlrendszerének útvonalait. Az eredeti INP-t a quality parancs nem írja át.

Linux/macOS parancs, szóközt tartalmazó útvonalakkal is:

```sh
"/opt/staci/bin/staci" --quality "/srv/jobs/123/control.json" --diagnostics-file "/srv/jobs/123/diagnostics.jsonl"
```

Windows PowerShell példa:

```powershell
& 'C:\STACI\staci.exe' --quality 'C:\jobs\123\control.json' --diagnostics-file 'C:\jobs\123\diagnostics.jsonl'
```

Nincs `-s`, `-q`, `-z`, `--quality-mode` vagy `-o` kiegészítés: a mód és a kimenet a
JSON-ban van. Backendből argumentumlistával indítsuk, ne összefűzött shellparanccsal.

A repository gyökeréből a hat konkrét minta parancsa:

```sh
./build/staci --quality examples/gui-quality/tracer-steady.json
./build/staci --quality examples/gui-quality/tracer-eps.json
./build/staci --quality examples/gui-quality/residence-steady.json
./build/staci --quality examples/gui-quality/residence-eps.json
./build/staci --quality examples/gui-quality/chlorine-steady.json
./build/staci --quality examples/gui-quality/chlorine-eps.json
```

Ezek elkülönülő `examples/gui-quality/results/<case>-<mode>/` könyvtárakba írnak.
A minták R1 reservoirból indítanak tracer/klórbetáplálást. Tracerhez bármely
létező közbenső junction is választható. A két chlorine JSON teljes, explicit
forráslistát és kezdeti koncentrációt mutat; az INP-örökléshez ezeket a kulcsokat
el kell hagyni. A residence nevű fájlok belső `case_type` értéke `water_age`.

## 6. Eredmények, színezés és állapotkezelés

| Fájl | GUI felhasználás |
| --- | --- |
| `results/run.json` | Futási beállítások, `status`: started / complete / partial / failed |
| `results/result-quality.jsonl` | Elsődleges egységes térképi/idősoros adatforrás |
| `diagnostics.jsonl` | Figyelmeztetések, hibák, futáskezdés és -befejezés |
| `result-steady-*.csv` vagy EPS `result-*.csv` | Táblázatos export |
| EPS `result.meta.json`, opcionális `result.h5` | EPS metaadatok és HDF5; a GUI ne követelje meg a HDF5-öt |

A quality JSONL **első sora metaadat**, utána jönnek az időpillanatok. Ne próbáljuk
az egész fájlt egyetlen JSON-objektumként olvasni. A metaadat `schema: 1` értéke a
kimeneti formátum verziója, nem a bemeneti control `schema_version: 3` mezője.
Olvassuk a `quantity`, `unit`, `mode`, `model` mezőket, ne fájlnévből következtessünk.
Egy tracer adatpillanat szerkezete például:

```json
{
  "time_s": 60,
  "nodes": {"J1": {"value": 0.0, "status": "valid"}},
  "links": {"P1": {"value": 7.64, "status": "valid", "aggregation": "volume_average", "transport_flow_m3s": 0.001}}
}
```

A fenti számok szemléltetők. Az ID-k alapján illesszük a már megrajzolt hálózathoz.
Csomópontszín: helyi érték; ágszín: térfogati átlag. EPS-ben az elérhető `time_s`
értékekből épüljön időcsúszka; részleges futásnál ne rajzoljunk a tényleges végidőn túl.
Tracer színskála 0–100%; vízkor és klór skálája legyen egységgel feliratozva.
`initial_value_retained` és `no_exchange` kapjon külön jelölést, például szürke vagy
szaggatott ábrázolást. `unbounded_age` null/NaN értékét ne konvertáljuk nullára,
ne vegyük bele a numerikus minimum/maximumba. Státusz és érték együtt kerüljön a tooltipbe.

| Kilépési kód | GUI állapot |
| --- | --- |
| 0 | Befejezett, figyelmeztetés lehetséges |
| 1 | Számítási/végrehajtási hiba |
| 2 | Hibás bemenet vagy nem támogatott beállítás |
| 3 | Részleges eredmény; ok és tényleges végidő megjelenítése |

A folyamatkilépést és a hozzá tartozó diagnosztikai `run_end` rekordot együtt
ellenőrizzük. A diagnosztikai rekordokat `run_id` alapján csoportosítsuk; a backend
job-id ettől külön azonosító. A `message` felhasználónak megmutatható, a `code`
gépi kategorizálásra szolgál. Timeout/megszakítás esetén ne állítsunk sikert.
Validációs hiba `run.json` létrehozása előtt is történhet; hiányzó fájlt kezelni kell.
A fájl puszta létezése nem bizonyít sikeres futást.

A zárt szelep mögötti hidraulikai regularizálás figyelmeztetése nem automatikus
számítási hiba, de nem bizonyít fizikai ellátást. Ne rejtsük el a
`HYDRAULICS.ISOLATED_COMPONENT`, `QUALITY.STAGNANT`, `QUALITY.AGE_UNBOUNDED` és
`QUALITY.TANK_LIMIT_HOLD` üzeneteket. Részletek: [diagnosztika](diagnostics.md),
[teljes quality szerződés](quality_control.md).
