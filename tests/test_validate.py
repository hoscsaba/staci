"""Static validator regressions: no solver execution, unchanged inputs, exact statistics."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--s24',type=Path,required=True);a=p.parse_args()
binary=a.binary.resolve()
model='''[JUNCTIONS]
A 10 2 P
X 12 0
Y 13 0
[RESERVOIRS]
R 50
[PIPES]
P1 R A 100 100 120 0 Open
P2 X Y 50 50 120 0 Open
[VALVES]
V A X 80 TCV 0 0
[STATUS]
V Closed
[PATTERNS]
P 1 2 3
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci validate ') as temp:
 root=Path(temp)
 def run(label,text=model,expected=0,target='partition',config=None,raw=None):
  work=root/label;work.mkdir();inp=work/'model.inp';inp.write_bytes(raw if raw is not None else text.encode())
  before=inp.read_bytes();output=work/'report';command=[str(binary),str(inp),'--target',target,'--output',str(output)]
  if config is not None:
   cfg=work/'config.json';cfg.write_text(json.dumps(config));command+=['--config',str(cfg)]
  proc=subprocess.run(command,cwd=work,capture_output=True,text=True,timeout=30)
  assert proc.returncode==expected,(label,proc.returncode,proc.stdout,proc.stderr)
  assert inp.read_bytes()==before
  report=json.loads((output/'report.json').read_text())
  assert report['hydraulic_simulation_performed'] is False
  assert not list(work.rglob('*.rrs')) and not list(work.rglob('*.ros')) and not list(work.rglob('*.hydraulics.json'))
  assert report['input']['bytes']==len(before)
  return report
 def codes(r):return {x['code'] for x in r['findings']}
 r=run('base');s=r['statistics']
 assert s['node_count']==4 and s['link_count']==3
 assert s['metrics']['pipe_length_m']['sum']==150
 assert math.isclose(s['metrics']['pipe_volume_m3']['sum'],math.pi/4*(.1**2*100+.05**2*50))
 assert math.isclose(s['demands']['positive_base_m3s'],.002)
 comps=r['topology']['initial_open_components'];island=next(c for c in comps if not c['has_head_reference'])
 assert set(island['nodes'])=={'X','Y'} and island['closed_boundary_links']==['V']
 assert r['topology']['non_valve_components']==2
 assert 'TOPOLOGY.ISOLATED_COMPONENT' in codes(r)
 assert len(r['topology']['physical_components'])==1
 assert r['summary']['errors']==0
 # Demand categories replace primary demand; signed injections remain valid.
 r=run('demands',model.replace('[OPTIONS]','[DEMANDS]\nA 3 P first\nA 4 P second\nX -1 P inflow\n[OPTIONS]'))
 assert math.isclose(r['statistics']['demands']['positive_base_m3s'],.007)
 assert math.isclose(r['statistics']['demands']['negative_base_inflow_m3s'],.001)
 # Different physical units must normalize correctly without constructing a solver.
 r=run('us',model.replace('UNITS LPS','UNITS GPM').replace('100 100 120','100 4 120'))
 assert math.isclose(r['statistics']['metrics']['pipe_diameter_m']['min'],.1016)
 assert math.isclose(r['statistics']['metrics']['pipe_length_m']['sum'],150*.3048)
 assert math.isclose(r['statistics']['demands']['positive_base_m3s'],2*.003785411784/60,rel_tol=1e-8)
 # Range warnings are advisory, preserve the original numeric evidence and line.
 r=run('tiny',model.replace('100 100 120','100 0.1 120'))
 assert 'DATA.RANGE' in codes(r)
 r=run('range-override',model.replace('100 100 120','100 0.1 120'),config={'diameter_m':[.00001,3]})
 assert 'DATA.RANGE' not in codes(r)
 # Multiple defects reported together; valid samples remain available.
 bad=model.replace('100 100 120','100 -1 120').replace('P2 X Y','P2 X missing').replace('[OPTIONS]','[STATUS]\nabsent Closed\n[OPTIONS]')
 r=run('broken',bad,2)
 assert r['statistics']['partial'] and r['summary']['errors']>=3
 assert not r['topology']['complete']
 assert 'INPUT.LINK_REFERENCE' in codes(r)
 run('nan',model.replace('100 100 120','100 NaN 120'),2)
 r=run('overflow',model.replace('100 100 120','1e308 1e308 120'),2)
 assert 'DATA.NUMERIC_OVERFLOW' in codes(r) and r['statistics']['partial']
 run('missing-demand',model.replace('[OPTIONS]','[DEMANDS]\nA\n[OPTIONS]'),2)
 run('unknown-pattern',model.replace('2 P','2 missing'),2)
 run('unknown-units',model.replace('UNITS LPS','UNITS BAD'),2)
 run('duplicate-id',model.replace('[RESERVOIRS]','A 5 1\n[RESERVOIRS]'),2)
 run('self-loop',model.replace('P1 R A','P1 A A'),2)
 # No head reference is meaningful for hydraulics but not required for partitioning.
 disconnected=model.replace('[JUNCTIONS]','[JUNCTIONS]\nZ 0 0')
 r=run('orphan',disconnected);assert 'TOPOLOGY.ORPHAN' in codes(r)
 run('orphan-hydro',disconnected,2,target='hydraulics')
 r=run('unsupported-flush',model.replace('TCV 0','PSV 10'),2,target='flushing')
 assert r['profiles']['flushing']['status']=='blocked'
 # Independent node/link ID namespaces: partition valid, flush inspector may reject.
 r=run('namespaces',model.replace('P1 R A','A R A'))
 assert r['summary']['errors']==0
 # Existing EPS time parser is reused, without executing EPS.
 r=run('times',model.replace('[END]','[TIMES]\nDURATION 2 DAYS\nPATTERN TIMESTEP 0:30\nSTART CLOCKTIME 12:00 AM\n[END]'))
 assert r['statistics']['times_seconds']['DURATION']==172800
 assert r['statistics']['times_seconds']['PATTERN TIMESTEP']==1800
 assert r['statistics']['times_seconds']['START CLOCKTIME']==0
 run('negative-time',model.replace('[END]','[TIMES]\nDURATION -1\n[END]'),2)
 run('bad-time',model.replace('[END]','[TIMES]\nDURATION 1:99\n[END]'),2)
 run('zero-step',model.replace('[END]','[TIMES]\nHYDRAULIC TIMESTEP 0\n[END]'),2)
 run('pump-curve',model.replace('[OPTIONS]','[PUMPS]\nPU R A HEAD MISSING\n[OPTIONS]'),2)
 run('curve-order',model.replace('[OPTIONS]','[CURVES]\nC 10 5\nC 1 4\n[OPTIONS]'),2)
 run('control-ref',model.replace('[OPTIONS]','[CONTROLS]\nLINK absent CLOSED AT TIME 1\n[OPTIONS]'),2)
 run('tank-levels',model.replace('[OPTIONS]','[TANKS]\nT 0 8 10 5 10 0\n[OPTIONS]'),2)
 run('bom-crlf',raw=('\ufeff'+model.replace('\n','\r\n')).encode())
 r=run('s24',raw=a.s24.read_bytes(),target='all')
 assert r['statistics']['node_count']==714 and r['statistics']['link_count']==731
 assert r['statistics']['elements']['TCV']==181 and r['statistics']['elements']['PRV']==11
 assert any(c['nodes']==['470690B'] and '470690' in c['closed_boundary_links'] for c in r['topology']['initial_open_components'])
 assert r['summary']['errors']==0
 assert r['profiles']['eps']['status']=='static_checks_passed'
 # No artificial hydraulic pressure or solved flag should be invented.
 assert 'pressure_m' not in json.dumps(r) and 'converged' not in json.dumps(r)
 # Shared EPS configuration parser detects unsupported/ignored controls.
 r=run('bad-control-grammar',model.replace('[OPTIONS]','[CONTROLS]\nLINK P1 CLOSED BANANAS\n[OPTIONS]'),2,target='eps')
 assert r['profiles']['eps']['status']=='blocked'
 r=run('quality-age',model.replace('HEADLOSS H-W','HEADLOSS H-W\nQUALITY AGE'),target='quality')
 assert r['profiles']['quality']['status']=='static_checks_passed'
 # Config and execution-option errors must not be silently ignored.
 for config in ({'diameter_m':[3,.1]}, {'unrecognized':[0,1]}):
  cfg=root/'invalid.json';cfg.write_text(json.dumps(config))
  proc=subprocess.run([str(binary),str(a.s24.resolve()),'--config',str(cfg)],cwd=root,capture_output=True,text=True)
  assert proc.returncode==2
 proc=subprocess.run([str(binary),str(a.s24.resolve()),'--max-iterations','10'],cwd=root,capture_output=True,text=True)
 assert proc.returncode==2 and 'does not accept' in proc.stderr
 help_run=subprocess.run([str(binary),'--help'],cwd=root,capture_output=True,text=True)
 assert help_run.returncode==0 and 'No hydraulic' in help_run.stdout and '--max-iterations' not in help_run.stdout
print('PASS staci_validate: static statistics, units, references, topology, profiles and unchanged S24_V3')
