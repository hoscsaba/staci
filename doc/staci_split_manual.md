# Hidraulikus hálózat részekre bontása

## Bevezetés

A `staci_split` program segítségével egy hidraulikus hálózat részhálózatokra bontható a következő szempontok szerint:

- Topológia: olyan részhálózatokat keresünk, melyeken belül maximális, ezeken kívül viszont minimális számú kapcsolat van.
- Érzékenység: ez esetben olyan csoportokat keresünk, melyeknek hasonló az össz-érzékenysége.
- Nyomásesés: ekkor a csoportok kumulált nyomásesése hasonló lesz.

## Topológiai felosztás és zárt kapcsolatok

Az `obj_type=modularity`, `weight_type=topology` mód hidraulikai megoldás
nélkül dolgozik. Az összes importált fizikai kapcsolatot figyelembe veszi,
a zárt csöveket és szelepeket is; a tagság ezért nem jelent hidraulikai
ellátottságot. A zárt szelep mögötti csomópont is megmarad a felosztásban.
Az import továbbra is ellenőrzi az elemeket, azonosítókat és végpontokat.
A nyomásesés-, érzékenység- és szenzorelhelyezési módokhoz továbbra is
érvényes, konvergált hidraulikai megoldás szükséges.

A cél DMA-k kijelölése: nem követelmény, hogy minden DMA önálló
vízforrással rendelkezzen. A határágak lezárásáról vagy méréséről a program
nem dönt. [S24_V3 példa mindkét vágási móddal](s24_v3_workflow.md).

## Quick start

A program futtatásához szükséges 

- a hálózatot tartalmazó `.spr` vagy EPANET `.inp` fájl, valamint
- a beállításokat tartalmazó XML- vagy JSON-fájl

A beállításfájl explicit kiválasztása:

```sh
staci_split --settings beallitasok.json --seed 12345
```

A kiterjesztés választja ki a formátumot. `--settings` nélkül a program a
munkakönyvtárban lévő `staci_split_settings.xml` fájlt, annak hiányában a
`staci_split_settings.json` fájlt használja. A relatív útvonalak mindkét esetben
a munkakönyvtárhoz képest értendők. [JSON-minta](../examples/config/staci_split_settings.json)
és [formátumleírás](json_inputs.md).

A program futtatása után keletkező eredmények:

- a `logfilename` beállítással megadott napló: a staci_split üzenetei;
- `staci-diagnostics.jsonl`: a közös hibák és figyelmeztetések (felülírható a `--diagnostics-file` opcióval).
- `sensitivity_matrix_<...>.csv`: az érzékenységeket tartalmazó fájl.
- `membership.txt`: a csomópontok és ágak tagsága.

## A `staci_split_settings.xml` felépítése

Egy tipikus beállításokat tartalmazó fájl alább látható.

``` xml
<settings>
    <global_debug_level>2</global_debug_level>
    <n_comm>2</n_comm>
    <fname>10x10.spr</fname> 
    <obj_type>modularity</obj_type>
   <weight_type>sensitivity</weight_type>
    <weight_type_mod>friction_coeff</weight_type_mod>
    <logfilename> staci_split.log</logfilename>
    <popsize>50</popsize>
    <ngen>100</ngen>
    <pmut> 0.5</pmut>
    <pcross> 0.6</pcross>
</settings>
```

- `global_debug_level (0,1,2,3)`:  logfile részletessége, a növekvő érték egyre több információt jelent.
- `n_comm (int>0)`: a létrehozni kíván csoportok száma. Nagy érték megadása esetén előfordulhat, hogy a végül létrehozott csoport száma ennél kisebb, azaz keletkezne üres csoportok is.
- `fname (string)`: a staci projektfájl neve
- `obj_type (modularity|A-optimalty|D-optimality)`: az optimalizálás célfüggvénye. Csoportokra bontás esetén a `modularity` használandó
- `weight_tpye (friction_coeff|demand|diameter)`: a súlyozás lehetséges értékei:
	- `obj_type = modularity` esetén
		- `topology`:  topológia (klasszikus modularitás)
		- `dp`: nyomásesés alapján
		- `sensitivity`: érzékenységek, ez esetben a `weight_type_mod` mezőt `friction_coeff` (súrlódási tényező), `demand` (fogyasztás) vagy `diameter` (csőátmérő) értékre lehet állítani
	-  `obj_type = A-optimality | D-optimality` esetén
		- `friction_coeff | diameter | demand` lehet.
- `logfilename`: a program kimenete, a az információgazdagság a `global_debug_level` értékével állítható be.
- `popsize`: GA populáció mérete
- `ngen`: GA generációk száma
- `pmut`: GA mutációs ráta
- `pcross`: GA keresztezés valószínűsége
## Allowed cut boundaries

Set `cut_mode` in JSON or XML settings:

- `any_link` (default): any physical link may cross a community boundary.
- `valves_only`: only valves may cross boundaries. All nodes connected through
  non-valve links (including pipes and pumps) remain in the same community.

Example JSON: `"cut_mode": "valves_only"`. XML:
`<cut_mode>valves_only</cut_mode>`. This option applies to modularity partitioning;
A/D-optimal sensor placement rejects `valves_only` rather than ignoring it.
The valve class includes EPANET TCV/PRV/PSV/PBV/FCV/GPV and native throttle valves.
A closed pipe still cannot be used as a valve boundary. A pipe bypass around a
valve prevents that valve from separating its endpoints.

Valve-only partitioning contracts non-valve components before assigning connected,
nonempty communities. An impossible community count or disconnected physical graph
returns `SPLIT.CUT_INFEASIBLE` before optimization. Existing closed valves remain
in the physical graph; the result describes possible closure boundaries, not
verified supply after closures. No valve state is changed in the input model.

## DMA boundary link export

Every successful modularity partition writes `boundary_links.csv` beside
`membership.txt`, in both `any_link` and `valves_only` modes. Each physical link
whose endpoints belong to different communities appears exactly once, including
closed links and parallel links. A partition without boundary links writes only
the header.

Columns: `link_id`, `link_type`, `start_node`, `end_node`, `start_dma`, `end_dma`,
`diameter_m`, `model_status`. DMA numbers are zero-based, matching membership.txt.
Start/end follow the model's endpoint order, not a computed flow direction.
Pipe type is PIPE; imported valves use their EPANET subtype (TCV, PRV, etc.).
Pumps use PUMP; other native elements retain their STACI type. Diameter is in
metres for pipes/valves; it is blank for elements without a reported diameter.
Native throttle valve diameter is the equivalent circular reference diameter.

`model_status` captures the loaded initial state before any hydraulic solve:
OPEN, CLOSED, ACTIVE (regulating valve), or CV (check-valve pipe). It does not
predict later controls or indicate a recommended closure/meter installation.
The export makes no closure or measurement decisions and does not change the model.

## Consumption balancing

Optional `balance_type` selects the balancing term for `obj_type=modularity`:
`degree` preserves the previous graph-strength balance (default), while `demand`
balances total positive base consumption across DMAs. Works with both `any_link`
and `valves_only`; JSON: `"balance_type": "demand"`, XML:
`<balance_type>demand</balance_type>`.

The maximized score is `1 - boundary_link_count / link_count - sum((D_i/D_total)^2)`,
where D_i is consumption in DMA i. Thus consumption balance is a trade-off with
the number of boundaries, not a guarantee of exactly equal consumption.
EPANET demand categories and the global demand multiplier are included; DEMANDS
records replace the primary JUNCTIONS demand, following importer semantics.
Time patterns, emitters and pressure-dependent delivered demand are excluded.
Negative demands represent injection and contribute zero; zero-demand nodes
remain assigned and preserve connectivity. Native models use their loaded demand.
No positive total consumption produces `SPLIT.DEMAND_BALANCE`; the implementation
does not silently revert to degree balancing. This setting is independent of
`weight_type_mod`, which configures sensitivity calculations.
