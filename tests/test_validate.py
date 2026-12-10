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
  eligibility=report['eligibility']
  assert json.loads((output/'eligibility.json').read_text())==eligibility
  assert eligibility['input']==report['input']
  assert eligibility['basis']=='static_input_checks_only'
  assert eligibility['runtime_feasibility_checked'] is False
  for group in ('solvers','calculation_modes'):
   for decision in eligibility[group].values():
    assert type(decision['allowed']) is bool
    assert decision['allowed']==(decision['blocking_reasons']==[])
    assert decision['status']==('allowed' if decision['allowed'] else 'blocked')
    for reason in decision['blocking_reasons']:
     assert reason['code'] and reason['message']
     if reason['finding_index'] is not None:
      finding=report['findings'][reason['finding_index']]
      assert all(reason[k]==finding[k] for k in ('code','message','element_id','line'))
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
 assert r['eligibility']['calculation_modes']['steady_state']['allowed']
 assert r['eligibility']['calculation_modes']['eps']['allowed']
 assert r['eligibility']['solvers']['partition']['allowed']
 assert r['eligibility']['solvers']['quality']['allowed']
 assert r['eligibility']['solvers']['calibration']['allowed']
 assert r['eligibility']['solvers']['calibration']['pending_configuration_checks']
 assert r['eligibility']['configuration_checked'] is False
 assert r['eligibility']['assumption']=='suitable_configuration_will_be_supplied'
 r_none=run('quality-none',model.replace('HEADLOSS H-W','HEADLOSS H-W\nQUALITY NONE'))
 assert r_none['eligibility']['solvers']['quality']['allowed']
 assert r_none['profiles']['quality']['status']=='static_checks_passed'
 assert r_none['support_inspections']['quality']['status']=='not_configured'
 # Demand categories replace primary demand; signed injections remain valid.
 r=run('demands',model.replace('[OPTIONS]','[DEMANDS]\nA 3 P first\nA 4 P second\nX -1 P inflow\n[OPTIONS]'))
 assert math.isclose(r['statistics']['demands']['positive_base_m3s'],.007)
 assert math.isclose(r['statistics']['demands']['negative_base_inflow_m3s'],.001)
 r=run('missing-default-pattern',model.replace('2 P','2').replace('UNITS LPS','UNITS LPS\nPATTERN missing'),target='hydraulics')
 assert not any(f['code']=='INPUT.PATTERN_REFERENCE' for f in r['findings'])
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
 for name in ('hydraulics','partition','flushing','eps','quality','calibration'):
  reasons=r['eligibility']['solvers'][name]['blocking_reasons']
  assert any(x['code']=='INPUT.LINK_REFERENCE' and x['element_id']=='absent' and x['line'] for x in reasons)
 assert r['summary']['selected_target_blocked']
 run('nan',model.replace('100 100 120','100 NaN 120'),2)
 r=run('overflow',model.replace('100 100 120','1e308 1e308 120'),2)
 assert 'DATA.NUMERIC_OVERFLOW' in codes(r) and r['statistics']['partial']
 assert any(x['code']=='DATA.NUMERIC_OVERFLOW' for x in r['eligibility']['calculation_modes']['steady_state']['blocking_reasons'])
 run('missing-demand',model.replace('[OPTIONS]','[DEMANDS]\nA\n[OPTIONS]'),2)
 r=run('unknown-pattern',model.replace('2 P','2 missing'),target='hydraulics')
 assert r['eligibility']['solvers']['partition']['allowed']
 assert r['eligibility']['solvers']['calibration']['allowed']
 assert not r['eligibility']['calculation_modes']['eps']['allowed']
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.002)
 run('unknown-pattern-partition',model.replace('2 P','2 missing'),target='partition')
 # Absent and undefined zero patterns mean constant base demand across consumers.
 zero=model.replace('2 P','2 0').replace('UNITS LPS','UNITS LPS\nPATTERN 0\nDEMAND MULTIPLIER 2')
 r=run('no-pattern-zero',zero,target='all')
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.004)
 assert all(d['allowed'] for d in r['eligibility']['solvers'].values())
 r=run('no-pattern-omitted',model.replace('2 P','2').replace('P 1 2 3',''),target='all')
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.002)
 r=run('real-pattern-zero',zero.replace('P 1 2 3','0 3 4'),target='all')
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.012)
 r=run('demand-zero',zero.replace('[OPTIONS]','[DEMANDS]\nA 3 0\n[OPTIONS]'),target='all')
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.006)
 run('unknown-units',model.replace('UNITS LPS','UNITS BAD'),2)
 run('duplicate-id',model.replace('[RESERVOIRS]','A 5 1\n[RESERVOIRS]'),2)
 run('self-loop',model.replace('P1 R A','P1 A A'),2)
 # No head reference is meaningful for hydraulics but not required for partitioning.
 disconnected=model.replace('[JUNCTIONS]','[JUNCTIONS]\nZ 0 0')
 r=run('orphan',disconnected);assert 'TOPOLOGY.ORPHAN' in codes(r)
 assert r['eligibility']['solvers']['partition']['allowed']
 assert r['eligibility']['calculation_modes']['steady_state']['allowed']
 assert r['eligibility']['solvers']['calibration']['allowed']
 assert r['eligibility']['solvers']['flushing']['allowed']
 run('orphan-hydro',disconnected,target='hydraulics')
 run('orphan-demand',disconnected.replace('Z 0 0','Z 0 1'),2,target='hydraulics')
 run('orphan-emitter',disconnected.replace('[OPTIONS]','[EMITTERS]\nZ 1\n[OPTIONS]'),2,target='hydraulics')
 r=run('unsupported-flush',model.replace('TCV 0','PSV 10'),target='flushing')
 assert r['profiles']['flushing']['status']=='static_checks_passed'
 assert any('TCV and PRV' in x['message'] for x in r['eligibility']['solvers']['flushing']['warnings'])
 # EPANET permits zero molecular diffusivity (no wall mass-transfer resistance).
 r=run('zero-diffusivity',model.replace('HEADLOSS H-W','HEADLOSS H-W\nDIFFUSIVITY 0'))
 assert not any(x['code']=='INPUT.OPTION_RANGE' for x in r['findings'])
 # A finite positive non-default viscosity must not block flushing inspection.
 r=run('flushing-viscosity',model.replace('HEADLOSS H-W','HEADLOSS D-W\nVISCOSITY 0.982157860636364'),target='flushing')
 assert r['eligibility']['solvers']['flushing']['allowed']
 # Independent node/link ID namespaces: partition valid, flush inspector may reject.
 r=run('namespaces',model.replace('P1 R A','A R A'))
 assert r['summary']['errors']==0
 # Existing EPS time parser is reused, without executing EPS.
 r=run('times',model.replace('[END]','[TIMES]\nDURATION 2 DAYS\nPATTERN TIMESTEP 0:30\nSTART CLOCKTIME 12:00 AM\n[END]'))
 assert r['statistics']['times_seconds']['DURATION']==172800
 assert r['statistics']['times_seconds']['PATTERN TIMESTEP']==1800
 assert r['statistics']['times_seconds']['START CLOCKTIME']==0
 run('negative-time',model.replace('[END]','[TIMES]\nDURATION -1\n[END]'),2,target='eps')
 run('bad-time',model.replace('[END]','[TIMES]\nDURATION 1:99\n[END]'),2,target='eps')
 run('zero-step',model.replace('[END]','[TIMES]\nHYDRAULIC TIMESTEP 0\n[END]'),2,target='eps')
 run('pump-curve',model.replace('[OPTIONS]','[PUMPS]\nPU R A HEAD MISSING\n[OPTIONS]'),2)
 run('curve-order',model.replace('[OPTIONS]','[CURVES]\nC 10 5\nC 1 4\n[OPTIONS]'))
 run('used-curve-order',model.replace('[OPTIONS]','[PUMPS]\nPU R A HEAD C\n[CURVES]\nC 10 5\nC 1 4\n[OPTIONS]'),2)
 run('control-ref',model.replace('[OPTIONS]','[CONTROLS]\nLINK absent CLOSED AT TIME 1\n[OPTIONS]'),2,target='eps')
 run('control-ref-steady',model.replace('[OPTIONS]','[CONTROLS]\nLINK absent CLOSED AT TIME 1\n[OPTIONS]'),target='hydraulics')
 # Optional tank volume curve '*' means cylindrical, not a missing curve.
 tank=model.replace('[OPTIONS]','[TANKS]\nT 0 5 0 10 10 0 * Yes\n[OPTIONS]')
 r=run('tank-no-curve',tank,target='all')
 assert r['statistics']['distinct_curves']==0
 assert not any('Volume curve' in x['message'] for x in r['findings'])
 run('tank-missing-named-curve',tank.replace('0 * Yes','0 missing Yes'),2,target='all')
 # Disabled quality with zero timestep must not block any INP eligibility.
 inactive=tank.replace('HEADLOSS H-W','HEADLOSS H-W\nQUALITY NONE').replace('[END]','[TIMES]\nQUALITY TIMESTEP 0:00\n[END]')
 r=run('inactive-quality-zero',inactive,target='all')
 assert all(d['allowed'] for d in r['eligibility']['solvers'].values())
 assert 'DATA.INACTIVE_QUALITY_TIMESTEP' in codes(r)
 active=inactive.replace('QUALITY NONE','QUALITY AGE')
 r=run('active-quality-zero',active,target='eps')
 for name in ('hydraulics','flushing','partition','calibration'):
  assert r['eligibility']['solvers'][name]['allowed']
 for name in ('eps','quality'):
  assert r['eligibility']['solvers'][name]['allowed']
 run('active-quality-zero-steady',active,target='hydraulics')
 run('active-quality-positive',active.replace('TIMESTEP 0:00','TIMESTEP 0:05'),target='all')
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
 r=run('bad-control-grammar',model.replace('[OPTIONS]','[CONTROLS]\nLINK P1 CLOSED BANANAS\n[OPTIONS]'),target='eps')
 assert r['profiles']['eps']['status']=='static_checks_passed'
 assert r['eligibility']['calculation_modes']['steady_state']['allowed']
 assert r['eligibility']['calculation_modes']['eps']['allowed']
 assert r['eligibility']['solvers']['calibration']['allowed']
 assert r['eligibility']['solvers']['quality']['allowed']
 assert any(x['code']=='SUPPORT.EPS_CONFIGURATION' for x in r['eligibility']['calculation_modes']['eps']['warnings'])
 r=run('quality-age',model.replace('HEADLOSS H-W','HEADLOSS H-W\nQUALITY AGE'),target='quality')
 assert r['profiles']['quality']['status']=='static_checks_passed'
 # Support limits never become launch blockers; incomplete EPS stays mode-specific.
 for label,text in [
     ('support-headloss',model.replace('HEADLOSS H-W','HEADLOSS C-M')),
     ('support-namespaces',model.replace('P1 R A','A R A')),
     ('support-coordinate',model.replace('[OPTIONS]','[COORDINATES]\nA bad 1\n[OPTIONS]'))]:
  r=run(label,text,target='all')
  assert all(d['allowed'] for d in r['eligibility']['solvers'].values())
  assert r['summary']['errors']==0 and r['summary']['warnings']>0
 r=run('missing-eps-data',model.replace('2 P','2 absent'),2,target='eps')
 for name in ('hydraulics','partition','flushing','calibration','quality','tracer','water_age','chlorine'):
  assert r['eligibility']['solvers'][name]['allowed']
 for name in ('quality','tracer','water_age','chlorine'):
  d=r['eligibility']['solvers'][name]
  assert d['calculation_modes']['steady_state']['allowed']
  assert not d['calculation_modes']['eps']['allowed']
  assert d['implementation_support_guaranteed'] is False
 assert not r['eligibility']['solvers']['eps']['allowed']
 r=run('steady-pattern-offset',model.replace('P 1 2 3','P 2 5 7').replace('[END]','[TIMES]\nDURATION 2 HOURS\nPATTERN START 1:00\n[END]'),target='hydraulics')
 assert math.isclose(r['statistics']['demands']['first_pattern_net_m3s'],.004)
 assert r['eligibility']['calculation_modes']['steady_state']['snapshot_semantics']['pattern_start_applied'] is False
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
