# GUI quality integráció – futtatható minták

A részletes [fejlesztői útmutató](../../doc/quality_gui_integration.md) tartalmazza
az űrlapmezőket, validációt, parancsokat és eredménykezelést.

| Menü | Steady | EPS |
| --- | --- | --- |
| Tracer | [tracer-steady.json](tracer-steady.json) | [tracer-eps.json](tracer-eps.json) |
| Residence time | [residence-steady.json](residence-steady.json) | [residence-eps.json](residence-eps.json) |
| Chlorine | [chlorine-steady.json](chlorine-steady.json) | [chlorine-eps.json](chlorine-eps.json) |

Minden minta a mellékelt `network.inp` fájlt használja. A repository gyökeréből:

```sh
./build/staci --quality examples/gui-quality/tracer-steady.json
```

A többi esetben a JSON fájl nevét cseréljük ki. A mintákat új, írható jobkönyvtárba
másolva abszolút STACI elérési úttal indítsuk. Az éles felület a `network.inp`
helyére a már betöltött modell aktuális pillanatképét írja, a forrás-ID-kat a
felhasználó választásából tölti. A mintaparaméterek demonstrációs adatok.
