"""End-to-end hydraulic assertions; no third-party Python packages required."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe, fixture = sys.argv[1:]
with tempfile.TemporaryDirectory(prefix='staci flushing ') as d:
    root = Path(d)
    inp = root / 'network.inp'
    original = Path(fixture).read_bytes()
    inp.write_bytes(original)
    nodes = root / 'nodes.txt'
    nodes.write_text('J1\nJ2\n')

    def run(label, *, model=inp, hydrants=nodes, extra=(), expected=0, threshold='.5'):
        out = root / label
        args = [exe, '--inp', str(model), '--hydrants', str(hydrants),
                '--hydrant-area-m2', '.002', '--loss-coefficient', '2',
                '--velocity-threshold-mps', threshold, '--output-dir', str(out), *extra]
        p = subprocess.run(args, capture_output=True, text=True, timeout=120)
        assert p.returncode == expected, (args, p.returncode, p.stdout, p.stderr)
        return out

    def rows(out, name):
        with (out / name).open() as f:
            return list(csv.DictReader(f))

    out = run('forward')
    scenarios = rows(out, 'scenarios.csv')
    assert len(scenarios) == 2 and all(r['status'] == 'ok' for r in scenarios)
    # Independently solve H-W pipe + outlet head balance by bisection.
    # Use the published resistance form implemented by STACI, independently of Newton.
    for r in scenarios:
        q = float(r['flow_m3s']); h = float(r['hydrant_pressure_head_m'])
        assert math.isclose(h, 2*(q/.002)**2/(2*9.81), abs_tol=1e-5)
        assert float(r['max_mass_residual_kgs']) < 1e-6
        pipe_count = 1 if r['hydrant_id'] == 'J1' else 2
        resistance = pipe_count * 100 / 120**1.852 / .1**4.871 * (4.727*.3048**4.871/.028316846592**1.852)
        lo, hi = 0., .1
        for _ in range(100):
            mid = (lo + hi)/2
            loss = resistance*mid**1.852 + 2*(mid/.002)**2/(2*9.81)
            if loss > 40: hi = mid
            else: lo = mid
        assert math.isclose(q, (lo+hi)/2, rel_tol=1e-6)
    pipes = rows(out, 'scenario_pipes.csv')
    assert len(pipes) == 4
    j2p2 = next(r for r in pipes if r['hydrant_id']=='J2' and r['pipe_id']=='P2')
    assert float(j2p2['velocity_mps']) < 0 and j2p2['above_threshold']=='1'
    j1p2 = next(r for r in pipes if r['hydrant_id']=='J1' and r['pipe_id']=='P2')
    assert abs(float(j1p2['flow_m3s'])) < 1e-9  # other hydrant stayed closed
    for r in pipes:
        q = float(next(s for s in scenarios if s['hydrant_id']==r['hydrant_id'])['flow_m3s'])
        if r is not j1p2:
            assert math.isclose(abs(float(r['flow_m3s'])), q, abs_tol=1e-8)
    nodes.write_text('J2\nJ1\n')
    reverse = run('reverse')
    indexed = lambda rr: {(r['hydrant_id'],r['pipe_id']):r for r in rr}
    reversed_pipes = indexed(rows(reverse,'scenario_pipes.csv'))
    for key, a in indexed(pipes).items():
        b = reversed_pipes[key]
        for field in ('above_threshold', 'newly_above_threshold'):
            assert a[field] == b[field]
        for field in ('flow_m3s', 'velocity_mps'):
            assert math.isclose(float(a[field]), float(b[field]), rel_tol=1e-6, abs_tol=1e-9)
    pump = root/'closed-pump.inp'
    pump.write_text(original.decode().replace('R1 40', 'R1 40\nR2 100').replace(
        '[OPTIONS]', '[PUMPS]\nPump R2 J1 POWER 10\n[STATUS]\nPump Closed\n[OPTIONS]'))
    pump_out = run('closed-pump', model=pump)
    assert json.loads((pump_out/'run.json').read_text())['initial_pump_states'] == {'Pump': False}
    for r in rows(pump_out, 'scenarios.csv'):
        ref = next(s for s in scenarios if s['hydrant_id']==r['hydrant_id'])
        assert math.isclose(float(r['flow_m3s']), float(ref['flow_m3s']), rel_tol=1e-6)
    assert inp.read_bytes()==original and not Path(str(inp)+'.ros').exists()
    # JSON adapter, including two separate assets sharing a node.
    js = root/'hydrants.json'
    js.write_text(json.dumps({'hydrants':[{'status':'matched','node_id':'J1','dxf_handle':'A'},
                                         {'status':'matched','node_id':'J1','dxf_handle':'B'}]}))
    shared = run('shared', hydrants=js)
    sr = rows(shared,'scenarios.csv')
    assert len(sr)==2 and math.isclose(float(sr[0]['flow_m3s']), float(sr[1]['flow_m3s']), rel_tol=1e-6)
    low = run('low-pressure',extra=('--min-pressure-head-m','35'),expected=3)
    assert all(r['status']=='below_min_pressure' for r in rows(low,'scenarios.csv'))
    assert rows(low,'pipes_above_threshold.csv') == []
    assert rows(low,'scenario_pipes.csv') == []
    # Ranking is adaptive, and opening times include the full reverse-flow route.
    plan = rows(out, 'flushing_plan.csv')
    assert [r['node_id'] for r in plan] == ['J2', 'J1']
    fields = list(plan[0])
    assert fields[fields.index('cumulative_volume_m3')+1] == 'cumulative_volume_percent'
    assert plan[0]['cumulative_volume_percent'] == '100.00'
    for row in plan:
        for key in ('qualifying_volume_m3','additional_volume_m3','cumulative_volume_m3'):
            assert row[key] == f"{float(row[key]):.2f}"
    single = root/'single-hydrant.txt'
    single.write_text('J1\n')
    partial = run('partial-coverage', hydrants=single)
    partial_plan = rows(partial, 'flushing_plan.csv')
    # Denominator includes the uncovered P2, so covering P1 is 50%, not 100%.
    assert len(partial_plan) == 1
    assert partial_plan[0]['cumulative_volume_percent'] == '50.00'
    assert float(plan[1]['additional_volume_m3']) == 0 and plan[1]['redundant'] == '1'
    assert all(float(r['opening_time_min']) > 0 for r in plan)
    for step in plan:
        active = [p for p in pipes if p['node_id']==step['node_id'] and p['above_threshold']=='1']
        expected = sum(100/abs(float(p['velocity_mps'])) for p in active)
        assert step['opening_time_min'] == f"{expected/60:.1f}"
        scenario = next(s for s in scenarios if s['node_id']==step['node_id'])
        flow = float(scenario['flow_m3s'])
        expected_vq = len(active)*math.pi*.1**2/4*100/flow
        assert math.isclose(float(step['hydrant_flow_m3s']), flow, rel_tol=1e-10)
        assert step['volume_over_flow_time_min'] == f"{expected_vq/60:.1f}"
        assert step['volume_over_flow_status']=='volume_over_flow_estimate'
    # The second step is redundant, but its full-volume exchange time is positive.
    assert float(plan[1]['volume_over_flow_time_min']) > 0
    no_coverage = run('no-coverage', threshold='100')
    for step in rows(no_coverage, 'flushing_plan.csv'):
        assert step['volume_over_flow_time_min'] == '0.0'
        assert step['volume_over_flow_status'] == 'no_qualifying_pipes'

    assert [r['node_id'] for r in rows(reverse,'flushing_plan.csv')] == ['J2','J1']
    assert rows(low,'flushing_plan.csv') == []
    assert float(plan[-1]['cumulative_volume_m3']) == float(plan[0]['qualifying_volume_m3'])
    # A large-diameter, slow connector separates two fast pipes. Only the
    # downstream fast pipe contributes to travel time; volume coverage is unchanged.
    disconnected = root/'slow-connector.inp'
    disconnected.write_text(original.decode().replace('J2 0 0', 'J2 0 0\nJ3 0 0').replace(
        'P2 J2 J1 100 100 120 0 Open',
        'P2 J2 J1 100 1000 120 0 Open\nP3 J2 J3 100 100 120 0 Open'))
    last = root/'last.txt'; last.write_text('J3\n')
    disconnected_out = run('slow-connector-result', model=disconnected, hydrants=last)
    travel = {p['pipe_id']: p for p in rows(disconnected_out,'pipe_travel_times.csv')}
    assert travel['P1']['status'] == 'ignored_no_qualifying_path'
    assert travel['P1']['travel_time_s'] == '' and json.loads(travel['P1']['route_json']) == []
    assert travel['P3']['status'] == 'ok'
    step = rows(disconnected_out,'flushing_plan.csv')[0]
    assert step['critical_pipe_id'] == 'P3'
    assert step['opening_time_min'] == f"{float(travel['P3']['travel_time_s'])/60:.1f}"
    assert step['qualifying_volume_m3'] == f"{2*math.pi*.1**2/4*100:.2f}"
    # Unknown node, duplicate node/asset, unsupported hydraulic inputs.
    nodes.write_text('unknown\n');run('unknown',expected=2)
    nodes.write_text('J1\nJ1\n');run('duplicate',expected=2)
    nodes.write_text('J1\n')
    for label, before, after in [
        ('closed','120 0 Open','120 0 Closed'),
        ('negative-minor','120 0 Open','120 -3 Open'),
        ('emitter','[END]','[EMITTERS]\nJ1 2\n[END]'),
        ('negative','R1 40','R1 -10'),
    ]:
        bad=root/(label+'.inp');bad.write_text(original.decode().replace(before,after))
        run(label,model=bad,expected=1 if label == 'negative' else 2)
    run('zero-threshold',threshold='0',expected=2)
    # Prevent accidental overwrite of old output.
    run('forward',expected=2)
    manifest=json.loads((out/'run.json').read_text())
    assert manifest['status']=='complete' and manifest['scenario_count']==2

    # Config paths are relative to the config, even when launched elsewhere.
    nodes.write_text('J1\nJ2\n')
    config_dir = root / 'config with spaces'
    config_dir.mkdir()
    config = dict(hydrant_area_m2=.002, total_loss_coefficient=2,
                  velocity_threshold_mps=.5, output_dir='results')
    config_path = config_dir / 'flushing.json'
    def config_run(data, expected=0, extra=()):
        config_path.write_text(json.dumps(data))
        p = subprocess.run([exe, '--inp', str(inp), '--hydrants', str(nodes),
                            '--config', str(config_path), *extra], cwd=root,
                           capture_output=True, text=True, timeout=120)
        assert p.returncode == expected, (p.stdout, p.stderr)
    config_run(config)
    result = json.loads((config_dir / 'results' / 'run.json').read_text())
    assert result['status'] == 'complete' and result['min_pressure_head_m'] == 0
    assert len(rows(config_dir / 'results', 'scenarios.csv')) == 2
    for changes in [dict(hydrant_area_m2='0.002'), dict(total_loss_coefficient=True),
                    dict(typo=1), dict(output_dir=''), dict(min_pressure_head_m=-1)]:
        config_run({**config, 'output_dir': 'invalid', **changes}, expected=2)
    missing = dict(config); del missing['hydrant_area_m2']
    config_run(missing, expected=2)
    config_run(dict(config, output_dir='duplicate'), expected=2,
               extra=('--loss-coefficient', '2'))
    config_run(dict(config, output_dir='filtered', min_pressure_head_m=35), expected=3)

    # Node IDs now live in config; export geometry/marking is independent of hydraulics.
    inp.write_text(original.decode().replace('[END]',
        '[COORDINATES]\nR1 0 0\nJ1 100 0\nJ2 200 0\n[VERTICES]\nP2 150 5\n[END]'))
    inline = dict(config, output_dir='exports', hydrant_node_ids=['J1', 'J2'],
                  write_network_files=True)
    def inline_run(data, expected=0):
        config_path.write_text(json.dumps(data))
        p = subprocess.run([exe, '--inp', str(inp), '--config', str(config_path)],
                           capture_output=True, text=True, timeout=120)
        assert p.returncode == expected, (p.stdout, p.stderr)
        return p
    exported = inline_run(inline)
    export_dir = config_dir / 'exports'
    assert 'qualifying pipe volume:' in exported.stdout
    assert 'Unique pipe volume' in (export_dir/'summary.txt').read_text()
    index = rows(export_dir, 'networks.csv')
    assert len(index) == 2
    def sections(path):
        result = {}; section = ''
        for line in path.read_text().splitlines():
            line = line.split(';')[0].strip()
            if not line: continue
            if line.startswith('['):
                section=line.strip('[]'); result.setdefault(section, [])
            else: result.setdefault(section, []).append(line.split())
        return result
    for entry in index:
        assert entry['network_file'] == f"networks/network_hydrant_{entry['node_id']}.inp"
        path = export_dir/entry['network_file']
        text = path.read_text()
        assert text.index('[JUNCTIONS]') < text.index('[PIPES]')
        doc = sections(path)
        assert doc['COORDINATES'] == [['R1','0','0'], ['J1','100','0'], ['J2','200','0']]
        assert doc['VERTICES'] == [['P2','150','5']]
        assert len(doc['EMITTERS']) == 1 and doc['EMITTERS'][0][0] == entry['node_id']
        assert math.isclose(float(doc['EMITTERS'][0][1]), .002*math.sqrt(2*9.81/2)*1000, rel_tol=1e-10)
        tags = {row[1]: row[2] for row in doc['TAGS'] if row[0]=='LINK'}
        qualifying = [row for row in rows(export_dir,'pipes_above_threshold.csv') if row['node_id']==entry['node_id']]
        assert {pipe for pipe,tag in tags.items() if tag=='FLUSHED'} == {row['pipe_id'] for row in qualifying}
        scenario = next(row for row in rows(export_dir,'scenarios.csv') if row['node_id']==entry['node_id'])
        assert scenario['qualifying_volume_m3'] == f"{len(qualifying)*math.pi*.1**2/4*100:.2f}"
        assert doc['TIMES'] == [['DURATION','0']]
        assert 'CONTROLS' not in doc and 'RULES' not in doc
    inline_run(dict(inline, output_dir='exports-off', write_network_files=False))
    assert not (config_dir/'exports-off'/'networks').exists()
    for change in [dict(hydrant_node_ids=[]), dict(hydrant_node_ids=['J1','J1']),
                   dict(hydrant_node_ids=['missing']), dict(hydrant_node_ids=[1]),
                   dict(write_network_files='true')]:
        inline_run({**inline, 'output_dir':'bad-inline', **change}, expected=2)
    inline_run(dict(inline, output_dir='invalid-exports', min_pressure_head_m=35), expected=3)
    for entry in rows(config_dir/'invalid-exports', 'networks.csv'):
        doc = sections(config_dir/'invalid-exports'/entry['network_file'])
        assert all(row[2]=='INVALID_SCENARIO' for row in doc['TAGS'] if row[0]=='LINK')
    # Explicit single keeps all existing hydraulic/ranking output unchanged.
    inline_run(dict(inline, output_dir='explicit-single', mode='single'))
    for name in ('flushing_plan.csv', 'scenarios.csv', 'scenario_pipes.csv'):
        assert (config_dir/'explicit-single'/name).read_bytes() == (export_dir/name).read_bytes()
    inline_run(dict(inline, output_dir='multi', mode='multi'))
    multi_dir = config_dir/'multi'
    multi_scenarios = rows(multi_dir, 'scenarios.csv')
    multi_plan = rows(multi_dir, 'flushing_plan.csv')
    assert len(multi_scenarios) == len(multi_plan) == 1
    scenario = multi_scenarios[0]
    assert scenario['hydrant_id'] == 'multi' and json.loads(scenario['node_id']) == ['J1', 'J2']
    assert scenario['status'] == 'ok'
    outlets = {row['node_id']: row for row in rows(multi_dir, 'scenario_hydrants.csv')}
    q1, q2 = [float(outlets[n]['flow_m3s']) for n in ('J1','J2')]
    h1, h2 = [float(outlets[n]['pressure_head_m']) for n in ('J1','J2')]
    assert q1 > 0 and q2 > 0
    # Independently verify both outlet laws, both pipe head losses and continuity.
    resistance = 100/120**1.852/.1**4.871*(4.727*.3048**4.871/.028316846592**1.852)
    assert math.isclose(40-h1, resistance*(q1+q2)**1.852, abs_tol=1e-5)
    assert math.isclose(h1-h2, resistance*q2**1.852, abs_tol=1e-5)
    for q,h in ((q1,h1),(q2,h2)):
        assert math.isclose(h, 2*(q/.002)**2/(2*9.81), abs_tol=1e-5)
    assert math.isclose(float(scenario['flow_m3s']), q1+q2, rel_tol=1e-9)
    assert math.isclose(float(scenario['hydrant_pressure_head_m']), min(h1,h2), abs_tol=1e-8)
    mpipes = {p['pipe_id']: p for p in rows(multi_dir, 'scenario_pipes.csv')}
    assert math.isclose(float(mpipes['P1']['flow_m3s']), q1+q2, rel_tol=1e-6)
    assert math.isclose(float(mpipes['P2']['flow_m3s']), -q2, rel_tol=1e-6)
    # Both pipes qualify, but common volume is counted only once.
    assert multi_plan[0]['qualifying_volume_m3'] == f"{2*math.pi*.1**2/4*100:.2f}"
    expected = sum(100/abs(float(p['velocity_mps'])) for p in mpipes.values())
    assert multi_plan[0]['opening_time_min'] == f"{expected/60:.1f}"
    assert multi_plan[0]['volume_over_flow_time_min'] == f"{2*math.pi*.1**2/4*100/(q1+q2)/60:.1f}"
    for row in rows(multi_dir, 'pipe_travel_times.csv'):
        route = json.loads(row['route_json'])
        assert route[0]['link_id'] == row['pipe_id'] and route[-1]['to'] == 'J2'
        assert math.isclose(sum(a['travel_time_s'] for a in route), float(row['travel_time_s']), rel_tol=1e-10)
    index = rows(multi_dir, 'networks.csv')
    assert len(index) == 1 and index[0]['network_file'] == 'networks/network_multi.inp'
    assert {e[0] for e in sections(multi_dir/index[0]['network_file'])['EMITTERS']} == {'J1','J2'}
    manifest = json.loads((multi_dir/'run.json').read_text())
    assert manifest['mode'] == 'multi' and manifest['scenario_count'] == 1
    inline_run(dict(inline, output_dir='multi-reverse', MODE='multi', hydrant_node_ids=['J2','J1']))
    assert rows(config_dir/'multi-reverse','scenarios.csv') == multi_scenarios
    inline_run(dict(inline, output_dir='multi-one', mode='multi', hydrant_node_ids=['J1']))
    one = rows(config_dir/'multi-one', 'scenarios.csv')[0]
    assert math.isclose(float(one['flow_m3s']), float(scenarios[0]['flow_m3s']), rel_tol=1e-6)
    inline_run(dict(inline, output_dir='multi-invalid', mode='multi', min_pressure_head_m=35), expected=3)
    assert len(rows(config_dir/'multi-invalid', 'scenarios.csv')) == 1
    assert rows(config_dir/'multi-invalid', 'flushing_plan.csv') == []
    for change in (dict(mode='bad'), dict(mode=1), dict(mode='single', MODE='multi')):
        inline_run(dict(inline, output_dir='bad-mode', **change), expected=2)
    # External asset lists cannot silently merge two outlets at one junction.
    config_path.write_text(json.dumps(dict(config, output_dir='multi-shared', mode='multi')))
    bad = subprocess.run([exe, '--inp', str(inp), '--hydrants', str(js),
                          '--config', str(config_path)], capture_output=True, text=True)
    assert bad.returncode == 2 and 'distinct hydrant nodes' in bad.stderr
    # Supplying both node IDs and an external list is ambiguous and rejected.
    config_run(inline, expected=2)

print('Flushing end-to-end checks passed')
