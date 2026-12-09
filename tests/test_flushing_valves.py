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
    # Pipe minor losses must affect the solution, and CV pipes must retain
    # their direction in both the solver and exported scenario networks.
    pipe_model = """[JUNCTIONS]
J 0 0
[RESERVOIRS]
R 60
[PIPES]
Feed R J 100 100 120 0 Open
Test R J 100 100 120 0 Open
[OPTIONS]
UNITS LPS
HEADLOSS H-W
TRIALS 200
[END]
"""
    plain, _ = run('pipe-plain', ('J',), text=pipe_model)
    lossy_text = pipe_model.replace('Test R J 100 100 120 0 Open',
                                   'Test R J 100 100 120 40 CV')
    lossy, _ = run('pipe-loss-cv', ('J',), text=lossy_text)
    def pipe_flow(out, pipe):
        return float(next(r for r in rows(out, 'scenario_pipes.csv')
                          if r['pipe_id'] == pipe)['flow_m3s'])
    assert 0 < pipe_flow(lossy, 'Test') < pipe_flow(plain, 'Test')
    assert float(rows(lossy, 'scenarios.csv')[0]['flow_m3s']) < float(rows(plain, 'scenarios.csv')[0]['flow_m3s'])
    for exported in (lossy / 'networks').glob('*.inp'):
        assert 'Test R J 100 100 120 40 CV' in exported.read_text()
    reversed_text = lossy_text.replace('Test R J', 'Test J R')
    reversed_cv, _ = run('pipe-reversed-cv', ('J',), text=reversed_text)
    assert abs(pipe_flow(reversed_cv, 'Test')) < 1e-10
    assert pipe_flow(reversed_cv, 'Feed') > 0
    reverse_open, _ = run('pipe-reversed-open', ('J',),
                         text=reversed_text.replace('40 CV', '40 Open'))
    assert pipe_flow(reverse_open, 'Test') < 0
    run('pipe-negative-loss', ('J',),
        text=pipe_model.replace('120 0 Open', '120 -1 Open'), expected=2)
    run('pipe-invalid-status', ('J',),
        text=pipe_model.replace('120 0 Open', '120 0 INVALID'), expected=2)
    # Reuse the shared D-W viscosity implementation; never normalize the input
    # to 1 just to pass the flushing inspector.
    dw = pipe_model.replace('HEADLOSS H-W', 'HEADLOSS D-W').replace('100 100 120', '100 100 0.1')
    viscosity_flows = []
    for label, viscosity in [('model', '0.982157860636364'), ('high', '10')]:
        text = dw.replace('[END]', 'VISCOSITY ' + viscosity + '\n[END]')
        out, _ = run('viscosity-' + label, ('J',), text=text)
        viscosity_flows.append(float(rows(out, 'scenarios.csv')[0]['flow_m3s']))
        assert (out / 'work/network.inp').read_text() == text
        exports = list((out / 'networks').glob('*.inp'))
        assert exports
        for export in exports:
            assert 'VISCOSITY ' + viscosity in export.read_text()
    assert 0 < viscosity_flows[1] < viscosity_flows[0]
    for label, value in [('zero', '0'), ('negative', '-1'), ('nan', 'NaN'), ('infinity', 'inf')]:
        run('viscosity-invalid-' + label, ('J',),
            text=dw.replace('[END]', 'VISCOSITY ' + value + '\n[END]'), expected=2)
    # Constant demand and default-pattern placeholders use the same semantics
    # as the steady importer. An explicitly defined pattern named 0 still works.
    constant = pipe_model.replace('J 0 0', 'J 0 1').replace('[END]', 'PATTERN 0\nDEMAND MULTIPLIER 2\n[END]')
    const_out, _ = run('constant-demand', ('J',), text=constant)
    zero_out, _ = run('zero-pattern', ('J',), text=constant.replace('J 0 1', 'J 0 1 0'))
    const_flow = float(rows(const_out, 'scenarios.csv')[0]['flow_m3s'])
    assert math.isclose(const_flow, float(rows(zero_out, 'scenarios.csv')[0]['flow_m3s']), rel_tol=1e-10)
    defined_zero = constant.replace('[END]', '[PATTERNS]\n0 3\n[END]')
    defined_out, _ = run('defined-zero-pattern', ('J',), text=defined_zero)
    assert float(rows(defined_out, 'scenarios.csv')[0]['flow_m3s']) < const_flow
    run('undefined-named-pattern', ('J',), text=constant.replace('PATTERN 0', 'PATTERN missing'), expected=2)
print('Flushing valve checks passed')
