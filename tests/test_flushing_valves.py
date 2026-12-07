"""TCV/PRV flushing, closed links, isolated terminals and scenario independence."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
model = '''[JUNCTIONS]
A 0 0
B 0 0
J1 0 0
J2 0 0.1
X 0 0
[RESERVOIRS]
R1 60
[PIPES]
P1 R1 A 100 150 120 0 Open
P2 B J1 100 100 120 0 Open
Bypass R1 J2 100 100 120 0 Closed
[VALVES]
T A B 150 TCV 3
V J1 J2 100 PRV 20 0
Dead B X 80 TCV 0 0
[STATUS]
Dead Closed
[COORDINATES]
X 10 10
[QUALITY]
X 0.6
[OPTIONS]
UNITS LPS
HEADLOSS H-W
TRIALS 200
[END]
'''

with tempfile.TemporaryDirectory(prefix='staci valve flushing ') as temp:
    root = Path(temp)
    inp = root / 'network.inp'
    inp.write_text(model)

    def run(label, nodes=('J1', 'J2'), text=model, expected=0, mode='single'):
        inp.write_text(text)
        config = root / (label + '.json')
        out = root / label
        config.write_text(json.dumps(dict(mode=mode, hydrant_area_m2=.002,
            total_loss_coefficient=2, velocity_threshold_mps=.5,
            min_pressure_head_m=0, write_network_files=True,
            hydrant_node_ids=nodes, output_dir=str(out))))
        result = subprocess.run([binary, '--inp', str(inp), '--config', str(config)],
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == expected, (label, result.returncode, result.stdout, result.stderr)
        assert inp.read_text() == text
        return out, result

    def rows(out, name):
        with (out / name).open() as stream:
            return list(csv.DictReader(stream))

    forward, result = run('forward')
    report = json.loads((forward / 'run.json').read_text())
    assert report['inactive_zero_demand_terminals'] == []
    assert report['excluded_closed_valves'] == []
    assert 'HYDRAULICS.ISOLATED_COMPONENT' in result.stderr
    assert (forward / 'work/network.inp').read_text() == model
    assert not (forward / 'work/active-network.inp').exists()
    dead_rows = [r for r in rows(forward, 'scenario_valves.csv') if r['valve_id'] == 'Dead']
    assert len(dead_rows) == 2
    assert all(r['status'] == 'CLOSED' and abs(float(r['flow_m3s'])) < 1e-10 for r in dead_rows)
    for row in rows(forward, 'scenarios.csv'):
        assert row['status'] == 'ok'
        q = float(row['flow_m3s']); h = float(row['hydrant_pressure_head_m'])
        assert math.isclose(q, .002 * math.sqrt(9.81*h), rel_tol=1e-7)
        assert float(row['max_mass_residual_kgs']) < 1e-6
        assert float(row['max_edge_residual']) < 1e-6
    # No flow or coverage across the physically closed bypass pipe.
    for row in rows(forward, 'scenario_pipes.csv'):
        if row['pipe_id'] == 'Bypass':
            assert abs(float(row['flow_m3s'])) < 1e-12
            assert row['above_threshold'] == '0'
    for export in (forward / 'networks').glob('*.inp'):
        text = export.read_text()
        assert 'Dead B X 80 TCV 0 0' in text and 'Dead Closed' in text
        assert '\nX 0 0\n' in text
    backward, _ = run('backward', ('J2', 'J1'))
    def index(out, name, key):
        return {tuple(row[k] for k in key): row for row in rows(out, name)}
    a = index(forward, 'scenario_valves.csv', ('hydrant_id', 'valve_id'))
    b = index(backward, 'scenario_valves.csv', ('hydrant_id', 'valve_id'))
    for key in a:
        assert a[key]['status'] == b[key]['status']
        assert math.isclose(float(a[key]['flow_m3s']), float(b[key]['flow_m3s']), abs_tol=1e-9)
    # The PRV remains regulating when its setpoint is attainable.
    assert a[('J2', 'V')]['status'] == 'ACTIVE'
    assert math.isclose(float(next(r for r in rows(forward, 'scenarios.csv') if r['node_id']=='J2')['hydrant_pressure_head_m']), 20, abs_tol=1e-5)
    # Force automatic PRV release in one scenario and regulation in another.
    switching = model.replace('PRV 20', 'PRV 45')
    switch_a, _ = run('switch-forward', ('A', 'J2'), text=switching)
    switch_b, _ = run('switch-backward', ('J2', 'A'), text=switching)
    va = index(switch_a, 'scenario_valves.csv', ('hydrant_id', 'valve_id'))
    vb = index(switch_b, 'scenario_valves.csv', ('hydrant_id', 'valve_id'))
    assert va[('A', 'V')]['status'] == 'ACTIVE', va
    assert va[('J2', 'V')]['status'] == 'OPEN', va
    for key in va:
        assert va[key]['status'] == vb[key]['status']
        assert math.isclose(float(va[key]['flow_m3s']), float(vb[key]['flow_m3s']), abs_tol=1e-9)
    run('multi', mode='multi')
    _, failed = run('isolated-hydrant', ('X',), expected=2)
    assert 'Hydrant has no supply' in failed.stderr
    # Never discard a terminal that demands water (including secondary demand).
    run('demand-island', text=model.replace('X 0 0\n', 'X 0 1\n'), expected=1)
    run('secondary-demand-island', text=model.replace('[QUALITY]', '[DEMANDS]\nX 1\n[QUALITY]'), expected=1)
    run('unsupported-valve', text=model.replace('PRV 20', 'FCV 20'), expected=2)
    # A closed TCV between supplied nodes must block flow, not merely report CLOSED.
    closed_model = model.replace('Bypass R1 J2 100 100 120 0 Closed',
                                 'Bypass R1 J2 100 100 120 0 Open').replace('Dead Closed', 'Dead Closed\nT Closed').replace('PRV 20', 'TCV 3')
    closed, _ = run('closed-tcv', text=closed_model)
    for row in rows(closed, 'scenario_valves.csv'):
        if row['valve_id'] == 'T':
            assert row['status'] == 'CLOSED'
            assert abs(float(row['flow_m3s'])) < 1e-12
print('Flushing valve checks passed')
