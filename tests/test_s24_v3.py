"""Release regression for the unchanged S24_V3 closed-valve network."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--mode', choices=['flushing', 'partition', 'hydraulics', 'calibration'], required=True)
p.add_argument('--binary', required=True)
a = p.parse_args()
binary = str(Path(a.binary).resolve())
fixture = Path(__file__).parent / 'regressions/s24_v3/S24_V3.inp'
data = fixture.read_bytes()
assert hashlib.sha256(data).hexdigest() == 'c638392cfaef3ecd118b65f269a3b633d9d55fabd1b72f200b9394e874b2d646'

def sections(text):
    result = {}; section = ''
    for line in text.splitlines():
        line = line.split(';', 1)[0].strip()
        if line.startswith('['):
            section = line.upper(); result.setdefault(section, [])
        elif line:
            result.setdefault(section, []).append(line.split())
    return result

network = sections(data.decode())
nodes = {row[0] for key in ('[JUNCTIONS]', '[RESERVOIRS]', '[TANKS]') for row in network.get(key, [])}
links = [row for key in ('[PIPES]', '[VALVES]', '[PUMPS]') for row in network.get(key, [])]
assert len(nodes) == 714 and len(links) == 731
assert ['470690', 'Closed'] in network['[STATUS]']
assert [row[:3] for row in links if row[0] == '470690'] == [['470690', '470690A', '470690B']]
assert len([row for row in links if '470690B' in row[1:3]]) == 1
assert float(next(row[2] for row in network['[JUNCTIONS]'] if row[0] == '470690B')) == 0

with tempfile.TemporaryDirectory(prefix='staci S24 release ') as temp:
    root = Path(temp)
    inp = root / 'S24_V3.inp'
    shutil.copyfile(fixture, inp)
    def execute(args, work, expected=0):
        result = subprocess.run([binary, *args], cwd=work, capture_output=True, text=True, timeout=120)
        assert result.returncode == expected, (result.returncode, result.stdout, result.stderr)
        assert inp.read_bytes() == data
        return result
    def rows(out, name):
        with (out / name).open() as stream:
            return list(csv.DictReader(stream))
    if a.mode == 'hydraulics':
        result = execute(['-s', str(inp)], root)
        solved = json.loads(Path(str(inp) + '.hydraulics.json').read_text())
        assert solved['converged'] and set(solved['nodes']) == nodes
        assert {key for key, row in solved['links'].items() if row['kind'] != 'boundary'} == {row[0] for row in links}
        assert solved['links']['470690']['enabled'] is False
        assert abs(solved['links']['470690']['flow_m3s']) < 1e-10
        for row in solved['nodes'].values():
            assert math.isfinite(row['head_m']) and math.isfinite(row['pressure_m'])
        assert math.isclose(solved['nodes']['470690B']['head_m'], solved['nodes']['470690A']['head_m'], abs_tol=1e-5)
        records = [json.loads(line) for line in (root / 'staci-diagnostics.jsonl').read_text().splitlines()]
        warnings = [row for row in records if row.get('code') == 'HYDRAULICS.ISOLATED_COMPONENT']
        assert len(warnings) == 1 and warnings[0]['severity'] == 'warning'
        assert "'470690B'" in warnings[0]['message'] and "'470690'" in warnings[0]['message']
        assert records[-1]['exit_code'] == 0 and records[-1]['error_count'] == 0
        assert 'HYDRAULICS.ISOLATED_COMPONENT' in result.stderr
    elif a.mode == 'calibration':
        # Synthetic single-period target: execution regression, not evidence
        # that the network has been calibrated against real measurements.
        cfg = dict(global_debug_level=0, Staci_debug_level=0,
            network_file=str(inp), dir_name=str(root)+'/', logfilename='calibrate.log',
            best_logfilename='calibrate-best.log', sollwert_dfile='targets.json',
            Start_of_Periods=0, Num_of_Periods=1, Spoil_Active_Pipes=False, dt=1.0,
            weight_p_err=1.0, type_of_pipe_selection='list', pipe_ids=['145746'],
            popsize=4, ngen=1, pmut=.2, pcross=.8)
        settings = root / 'settings.json'; settings.write_text(json.dumps(cfg))
        (root / 'targets.json').write_text(json.dumps({'measurements':[
            {'id':'123702', 'type':'node', 'values':[30.0]}]}))
        result = execute(['--settings', str(settings), '--seed', '12345'], root)
        assert (root / 'calibrate-best.log').is_file()
        records = [json.loads(line) for line in (root / 'staci-diagnostics.jsonl').read_text().splitlines()]
        warnings = [row for row in records if row.get('code') == 'HYDRAULICS.ISOLATED_COMPONENT']
        assert warnings and all(row['severity']=='warning' and "'470690B'" in row['message'] for row in warnings)
        assert records[-1]['exit_code'] == 0 and records[-1]['error_count'] == 0
        assert 'HYDRAULICS.ISOLATED_COMPONENT' in result.stderr
    elif a.mode == 'flushing':
        def flush(label, ids, expected=0):
            out = root / label
            cfg = root / (label + '.json')
            cfg.write_text(json.dumps(dict(mode='single', hydrant_area_m2=.002,
                total_loss_coefficient=2, velocity_threshold_mps=.5,
                min_pressure_head_m=0, write_network_files=True,
                hydrant_node_ids=ids, output_dir=str(out))))
            result = execute(['--inp', str(inp), '--config', str(cfg)], root, expected)
            return out, result
        out, result = flush('supplied', ['123702', '124860B', '123568'])
        report = json.loads((out / 'run.json').read_text())
        assert report['inactive_zero_demand_terminals'] == []
        assert report['excluded_closed_valves'] == []
        assert report['hydraulic_isolation_handling'] == 'epanet_closed_link_regularization'
        assert not (out / 'work/active-network.inp').exists()
        assert 'HYDRAULICS.ISOLATED_COMPONENT' in result.stderr
        assert (out / 'work/network.inp').read_bytes() == data
        scenarios = rows(out, 'scenarios.csv')
        assert {row['node_id'] for row in scenarios} == {'123702', '124860B', '123568'} and len(scenarios) == 3
        for row in scenarios:
            assert row['status'] == 'ok' and row['converged'] == '1'
            q = float(row['flow_m3s']); h = float(row['hydrant_pressure_head_m'])
            assert math.isfinite(q) and q > 0 and h > 0
            assert math.isclose(q, .002 * math.sqrt(9.81*h), rel_tol=1e-7)
            assert float(row['min_pressure_head_m']) >= 0
            assert float(row['max_mass_residual_kgs']) < 1e-6
            assert float(row['max_edge_residual']) < 1e-6
        for row in rows(out, 'scenario_pipes.csv'):
            if row['pipe_id'] == '506524':
                assert abs(float(row['flow_m3s'])) < 1e-12 and row['above_threshold'] == '0'
        exports = list((out / 'networks').glob('*.inp'))
        assert len(exports) == 3
        for export in exports:
            exported = sections(export.read_text())
            assert len(exported['[EMITTERS]']) == 1
            assert ['470690', 'Closed'] in exported['[STATUS]']
            assert any(row[0] == '470690B' for row in exported['[JUNCTIONS]'])
        negative, _ = flush('negative', ['470690A'], 3)
        row, = rows(negative, 'scenarios.csv')
        assert row['status'] == 'negative_pressure' and row['converged'] == '1'
        assert float(row['min_pressure_head_m']) < 0 and int(row['qualifying_pipe_count']) == 0
        _, isolated = flush('isolated', ['470690B'], 2)
        assert 'Hydrant has no supply' in isolated.stderr
    else:
        adjacency = {node: set() for node in nodes}
        for row in links:
            adjacency[row[1]].add(row[2]); adjacency[row[2]].add(row[1])
        memberships = []
        for label in ('first', 'repeat', 'valves-only', 'first-demand', 'valves-only-demand'):
            work = root / label; work.mkdir()
            cfg = work / 'settings.json'
            cfg.write_text(json.dumps(dict(fname=str(inp), global_debug_level=0, n_comm=3,
                weight_type='topology', weight_type_mod='diameter', logfilename='split.log',
                obj_type='modularity', popsize=20, ngen=50, pmut=.25, pcross=.8,
                cut_mode='valves_only' if label.startswith('valves-only') else 'any_link',
                balance_type='demand' if label.endswith('-demand') else 'degree')))
            execute(['--settings', str(cfg), '--seed', '12345', '--max-iterations', '1'], work)
            membership = (work / 'membership.txt').read_text()
            memberships.append(membership)
            groups = [[x.strip() for x in line.split(';')[1:] if x.strip()]
                      for line in membership.splitlines() if line.startswith('#')]
            assert len(groups) == 3 and all(groups)
            assigned = [node for group in groups for node in group]
            assert len(assigned) == len(set(assigned)) == 714 and set(assigned) == nodes
            community = {node: i for i, group in enumerate(groups) for node in group}
            boundaries = rows(work, 'boundary_links.csv')
            expected = {row[0]: row for row in links if community[row[1]] != community[row[2]]}
            assert len(boundaries) == len(expected) and {row['link_id'] for row in boundaries} == set(expected)
            pipe_ids = {row[0] for row in network['[PIPES]']}
            statuses = {row[0]: row[1].upper() for row in network['[STATUS]']}
            for row in boundaries:
                source = expected[row['link_id']]
                pipe = source[0] in pipe_ids
                assert row['start_node'] == source[1] and row['end_node'] == source[2]
                assert int(row['start_dma']) == community[source[1]]
                assert int(row['end_dma']) == community[source[2]]
                assert row['link_type'] == ('PIPE' if pipe else source[4].upper())
                assert math.isclose(float(row['diameter_m']), float(source[4] if pipe else source[3])/1000, abs_tol=1e-12)
                status = statuses.get(source[0], source[7].upper() if pipe and len(source)>7 else 'OPEN' if pipe else 'ACTIVE')
                if status not in ('OPEN', 'CLOSED', 'ACTIVE', 'CV'): status = 'ACTIVE'
                assert row['model_status'] == status, (row, source, status)
                if label.startswith('valves-only'): assert not pipe
            print(label, 'boundary links:', len(boundaries))
            if label.startswith('valves-only'):
                community = {node: i for i, group in enumerate(groups) for node in group}
                for key in ('[PIPES]', '[PUMPS]'):
                    for row in network.get(key, []):
                        assert community[row[1]] == community[row[2]], row[0]
                assert any(community[row[1]] != community[row[2]] for row in network['[VALVES]'])
            for group in map(set, groups):
                found = {next(iter(group))}; todo = list(found)
                while todo:
                    for node in (adjacency[todo.pop()] & group) - found:
                        found.add(node); todo.append(node)
                assert found == group
            records = [json.loads(line) for line in (work / 'staci-diagnostics.jsonl').read_text().splitlines()]
            assert not any(row.get('code', '').startswith('HYDRAULICS.') for row in records)
        assert memberships[0] == memberships[1]
        assert not Path(str(inp) + '.rrs').exists()
assert fixture.read_bytes() == data
print('S24_V3 ' + a.mode + ' release regression passed')
