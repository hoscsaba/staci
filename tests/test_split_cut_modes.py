"""Boundary constraints must hold even with bypasses and parallel links."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
model = '''[JUNCTIONS]
A 0 0
B 0 0
C 0 0
D 0 0
[RESERVOIRS]
R 40
[PIPES]
P1 R A 100 100 120 0 Open
P2 B C 100 100 120 0 Closed
[VALVES]
V1 A B 100 TCV 0 0
V2 C D 100 PRV 20 0
[STATUS]
V2 Closed
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci cut modes ') as temp:
    root = Path(temp)
    def run(label, mode=None, count=3, text=model, fail=False, xml=False):
        work = root / label; work.mkdir()
        inp = work / 'network.inp'; inp.write_text(text)
        cfg = dict(fname=str(inp), global_debug_level=0, n_comm=count,
                   weight_type='topology', weight_type_mod='diameter', logfilename='split.log',
                   obj_type='modularity', popsize=8, ngen=5, pmut=.25, pcross=.8)
        if mode is not None: cfg['cut_mode'] = mode
        settings = work / ('settings.xml' if xml else 'settings.json')
        if xml:
            from xml.sax.saxutils import escape
            settings.write_text('<settings>'+''.join(f'<{k}>{escape(str(v))}</{k}>' for k,v in cfg.items())+'</settings>')
        else: settings.write_text(json.dumps(cfg))
        result = subprocess.run([binary, '--settings', str(settings), '--seed', '12345'],
                                cwd=work, capture_output=True, text=True, timeout=60)
        assert inp.read_text() == text
        if fail:
            assert result.returncode == 2, (label, result.stdout, result.stderr)
            assert 'SPLIT.CUT_INFEASIBLE' in result.stderr or 'INPUT.CONFIG' in result.stderr
            assert not (work / 'membership.txt').exists()
            return
        assert result.returncode == 0, (label, result.stdout, result.stderr)
        membership = (work / 'membership.txt').read_text()
        groups = [line.split(';')[1:] for line in membership.splitlines() if line.startswith('#')]
        assigned = {node.strip(): i for i,g in enumerate(groups) for node in g if node.strip()}
        assert len(groups) == count and len(set(assigned.values())) == count
        assert set(assigned) == {'R','A','B','C','D'}
        if mode == 'valves_only':
            assert assigned['R'] == assigned['A'] and assigned['B'] == assigned['C']
        with (work / 'boundary_links.csv').open() as stream:
            boundary = list(csv.DictReader(stream))
        assert len({row['link_id'] for row in boundary}) == len(boundary)
        for row in boundary:
            assert int(row['start_dma']) == assigned[row['start_node']]
            assert int(row['end_dma']) == assigned[row['end_node']]
            assert row['start_dma'] != row['end_dma']
            if mode == 'valves_only': assert row['link_type'] in ('TCV', 'PRV', 'PSV', 'PBV', 'FCV')
        if mode == 'valves_only' and count == 3 and text == model:
            assert {row['link_id'] for row in boundary} == {'V1', 'V2'}
            closed = next(row for row in boundary if row['link_id'] == 'V2')
            assert closed['model_status'] == 'CLOSED' and float(closed['diameter_m']) == .1
        if count == 1: assert boundary == []
        return membership, assigned
    assert run('default')[0] == run('any', 'any_link')[0]
    _, valves = run('valves', 'valves_only')
    assert valves['A'] != valves['B'] and valves['C'] != valves['D']
    assert run('xml', 'valves_only', xml=True)[1] == valves
    # Force the regulating valve onto a boundary independently of optimizer/platform.
    for kind in ('PRV', 'PSV', 'PBV', 'FCV'):
        for suffix, status_line, expected in (
                ('automatic', '', 'ACTIVE'), ('open', 'V2 Open', 'OPEN'),
                ('closed', 'V2 Closed', 'CLOSED'), ('numeric', 'V2 15', 'ACTIVE')):
            label = kind + '-' + suffix
            text = model.replace('100 PRV 20', '100 ' + kind + ' 20').replace('V2 Closed', status_line)
            run(label, 'valves_only', text=text)
            with (root / label / 'boundary_links.csv').open() as stream:
                valve = next(row for row in csv.DictReader(stream) if row['link_id'] == 'V2')
            assert valve['model_status'] == expected, (label, valve)
    run('impossible', 'valves_only', count=4, fail=True)
    run('any-four', 'any_link', count=4)
    bypass = model.replace('[VALVES]', 'Bypass A B 10 100 120 0 Open\n[VALVES]')
    run('bypass-impossible', 'valves_only', text=bypass, fail=True)
    _, bypass_groups = run('bypass', 'valves_only', count=2, text=bypass)
    assert bypass_groups['A'] == bypass_groups['B']
    parallel = model.replace('[STATUS]', 'V3 A B 100 TCV 0 0\n[STATUS]')
    run('parallel-valves', 'valves_only', text=parallel)
    no_valves = model.replace('V1 A B 100 TCV 0 0', '').replace('V2 C D 100 PRV 20 0', '').replace('V2 Closed', '').replace('[VALVES]', 'P3 A B 10 100 120 0 Open\nP4 C D 10 100 120 0 Open\n[VALVES]')
    run('no-valves', 'valves_only', text=no_valves, fail=True)
    run('single', 'valves_only', count=1, text=no_valves)
    run('invalid-option', 'unknown', fail=True)
print('Partition cut mode checks passed')
