# S24_V3: closed-valve worked example

The unchanged fixture `tests/regressions/s24_v3/S24_V3.inp` contains 714 nodes
and 731 physical links. Closed TCV 470690 separates zero-demand node 470690B
from 470690A. Keep that closed state when reproducing this example.

## Steady tracer from an intermediate junction

From the repository root, create a writable job directory:

```sh
mkdir -p runs/s24
cp tests/regressions/s24_v3/S24_V3.inp runs/s24/S24_V3.inp
```

Save this as `runs/s24/tracer.json`:

```json
{
  "schema_version": 3,
  "inp_name": "S24_V3.inp",
  "case_type": "tracer",
  "mode": "steady",
  "source_node": "123680",
  "output_folder": "tracer-results"
}
```

```sh
./build/staci --quality runs/s24/tracer.json
```

The origin is an intermediate branching junction, not a reservoir. Its water
is continuously marked at 100%. The checked example gives 27 nodes at 100%,
104 mixed nodes, 434 at zero, and 149 retaining initial values without exchange.
Those 149 are not all disconnected islands: stagnant dead ends are included.
`HYDRAULICS.ISOLATED_COMPONENT` and quality stagnation warnings are expected.
Use per-element statuses when drawing results: color retained/no-exchange regions
separately instead of presenting their initial zeros as a unique steady result.

For a plot, read node coordinates from `[COORDINATES]` and intermediate link
points from `[VERTICES]`. Match IDs to `result-quality.jsonl`; node values are
local percentages and link values are volume averages. STACI writes numerical
results; plotting is a separate postprocessing step.

To run EPS, change `mode` to `eps`, add `tmax_s: 7200` and `dt_s: 60`, and choose
a separate output directory. Water age instead uses `case_type: water_age` and
omits `source_node`. See [all six quality examples](../examples/quality/README.md)
for chlorine and [the control contract](quality_control.md) for horizon handling.

## DMA partitioning in both modes

Save `runs/s24/partition.json` with the following content:

```json
{
  "global_debug_level": 1,
  "n_comm": 2,
  "weight_type": "topology",
  "weight_type_mod": "diameter",
  "fname": "S24_V3.inp",
  "logfilename": "split.log",
  "obj_type": "modularity",
  "popsize": 4,
  "ngen": 2,
  "pmut": 0.25,
  "pcross": 0.8,
  "cut_mode": "any_link",
  "balance_type": "demand"
}
```

```sh
(cd runs/s24 && ../../build/staci_split --settings partition.json --seed 12345)
```

Before the second run, preserve `membership.txt`, `boundary_links.csv` and logs
in another directory. Change `cut_mode` to `valves_only` and run the same command.
These small GA settings demonstrate execution, not an optimized DMA design.
Relative optimizer paths use the working directory, unlike quality JSON paths.

`any_link` permits any physical boundary; `valves_only` keeps all non-valve
connections inside communities. `balance_type: demand` balances positive base
consumption, not time-dependent delivered demand. No independent water source
per DMA is required. Boundary exports identify links and loaded states; they do
not decide which connections to close or meter. No input valve is switched.
See [the splitter manual](staci_split_manual.md) for columns and objective details.

## Hydraulics and flushing

```sh
./build/staci -s runs/s24/S24_V3.inp
```

Hydraulics returns a numerical result with the isolation warning; the head at
470690B is regularized, not a physical supply prediction. Flushing preserves
this topology and supports its TCV/PRV valves. Provide at least one valid supplied
junction and `mode: single` for independent, one-open-at-a-time scenarios.
An isolated outlet or unacceptable pressure remains a failed flushing case;
see [configuration and feasibility checks](flushing.md).

The mandatory `s24_v3_*` release tests cover hydraulics, flushing, partitioning,
calibration and quality. Focused examples do not replace the full release gate.
