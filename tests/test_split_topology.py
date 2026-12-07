"""Topology-only partitioning retains closed links without a hydraulic solve."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

p=argparse.ArgumentParser()
p.add_argument('--split',required=True);p.add_argument('--staci',required=True)
a=p.parse_args();split=str(Path(a.split).resolve());staci=str(Path(a.staci).resolve())
model='''[JUNCTIONS]
J1 0 1
J2 0 1
X 0 0
[RESERVOIRS]
R1 40
[PIPES]
P1 R1 J1 100 100 120 0 Open
P2 J1 J2 100 100 120 0 Open
[VALVES]
V J2 X 80 TCV 0 0
[STATUS]
V Closed
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci split topology ') as d:
 root=Path(d)
 def run(label,text=model,weight='topology',expected=0,extra=()):
  work=root/label;work.mkdir();inp=work/'network.inp';inp.write_text(text)
  cfg=dict(fname=str(inp),global_debug_level=0,n_comm=2,weight_type=weight,
           weight_type_mod='diameter',logfilename='split.log',obj_type='modularity',
           popsize=4,ngen=3,pmut=.25,pcross=.8)
  settings=work/'settings.json';settings.write_text(json.dumps(cfg))
  proc=subprocess.run([split,'--settings',str(settings),'--seed','12345',*extra],cwd=work,capture_output=True,text=True,timeout=60)
  assert proc.returncode==expected,(label,proc.returncode,proc.stdout,proc.stderr)
  assert inp.read_text()==text
  return work,proc
 work,_=run('closed',extra=('--max-iterations','1'))
 membership=(work/'membership.txt').read_text()
 groups=[set(x.strip() for x in line.split(';')[1:] if x.strip()) for line in membership.splitlines() if line.startswith('#')]
 assert len(groups)==2 and all(groups)
 assert sum(map(len,groups))==4 and set.union(*groups)=={'R1','J1','J2','X'}
 assert 'empty comm: 0' in membership
 # Connectivity is evaluated on physical links, including the closed valve.
 adjacency={'R1':{'J1'},'J1':{'R1','J2'},'J2':{'J1','X'},'X':{'J2'}}
 for group in groups:
  found={next(iter(group))};todo=list(found)
  while todo:
   for n in adjacency[todo.pop()]&group-found:found.add(n);todo.append(n)
  assert found==group
 records=[json.loads(line) for line in (work/'staci-diagnostics.jsonl').read_text().splitlines()]
 assert not any(r.get('code','').startswith('HYDRAULICS.') for r in records)
 assert not (work/'network.inp.rrs').exists()
 assert not (work/'network.inp.hydraulics.json').exists()
 opened,_=run('open',model.replace('V Closed','V Open'))
 assert (opened/'membership.txt').read_text()==membership
 altered,_=run('different-hydraulics',model.replace('R1 40','R1 -100').replace('J1 0 1','J1 500 1000'))
 assert (altered/'membership.txt').read_text()==membership
 # Only source connectivity is relaxed; malformed topology remains an error.
 run('unknown-endpoint',model.replace('V J2 X','V J2 missing'),expected=2)
 run('invalid-diameter',model.replace('80 TCV','0 TCV'),expected=2)
 # Hydraulic modes now regularize closed boundaries, with a warning.
 _, pressure = run('pressure-drop',weight='dp')
 assert 'HYDRAULICS.ISOLATED_COMPONENT' in pressure.stderr
 hydro=subprocess.run([staci,'-s',str(work/'network.inp')],cwd=work,capture_output=True,text=True,timeout=60)
 assert hydro.returncode==0 and 'HYDRAULICS.ISOLATED_COMPONENT' in hydro.stderr
 # Nonconvergence must not produce pressure-drop weights or membership.
 failed,proc=run('nonconvergence',model.replace('V Closed','V Open'),weight='dp',expected=1,extra=('--max-iterations','1'))
 assert 'SPLIT.HYDRAULICS' in proc.stderr and not (failed/'membership.txt').exists()
print('Topology-only split checks passed')
