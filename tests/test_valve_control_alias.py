"""VALVE controls must have identical hydraulic behavior to LINK controls."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True)
binary=p.parse_args().binary.resolve()
model='''[JUNCTIONS]
J 0 1
[RESERVOIRS]
R 50
[PIPES]
P R J 100 100 120 0 OPEN
[VALVES]
V R J 100 TCV 2 0
[CONTROLS]
LINK V OPEN AT CLOCKTIME 1 AM
LINK V CLOSED AT CLOCKTIME 4:30 PM
LINK V 8 AT TIME 2:15
[TIMES]
DURATION 48:00
HYDRAULIC TIMESTEP 1:00
REPORT TIMESTEP 0:30
START CLOCKTIME 12 AM
[OPTIONS]
UNITS LPS
HEADLOSS H-W
QUALITY NONE
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci-valve-alias-') as tmp:
    root=Path(tmp);outputs=[]
    for case,keyword in enumerate(('LINK','VALVE','vAlVe')):
        folder=root/str(case);folder.mkdir();inp=folder/'network.inp'
        text=model.replace('LINK V',keyword+' V');inp.write_text(text)
        result=subprocess.run([str(binary),'--epanet-eps',str(inp),'-o',str(folder/'eps')],cwd=folder,capture_output=True,text=True,timeout=60)
        assert result.returncode==0,(keyword,result.stderr)
        assert inp.read_text()==text
        diagnostics=[json.loads(l) for l in (folder/'staci-diagnostics.jsonl').read_text().splitlines()]
        assert not any('ignored' in d.get('message','').lower() for d in diagnostics), diagnostics
        summary=dict(csv.reader((folder/'eps-summary.csv').open()))
        assert summary['simple_controls']=='3',summary
        frames=[json.loads(l) for l in (folder/'eps-transport.jsonl').read_text().splitlines()][1:]
        states={r['activation_time_s']:r for r in frames}
        for time in (59400,145800):assert not states[time]['links']['V']['enabled']
        for time in (3600,90000):assert states[time]['links']['V']['enabled']
        assert 8100 in states, 'Numeric setting event must split the hydraulic step'
        assert all(r['converged'] for r in frames)
        outputs.append([(r['activation_time_s'],r['end_time_s'],r['nodes'],r['links']) for r in frames])
    assert outputs[0]==outputs[1]==outputs[2]
print('VALVE alias: settings, off-grid events and two-day clock recurrence passed')
