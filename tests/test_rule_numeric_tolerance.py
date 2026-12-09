"""EPANET numeric RULE tolerance in SI/US units, without relaxing time predicates."""
import argparse,json,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);binary=p.parse_args().binary.resolve()
BASE='''[JUNCTIONS]
J 0 1
[RESERVOIRS]
R 50
[TANKS]
T 0 {level} 0 5 10 0
[PIPES]
P R J 100 100 120 0 OPEN
[VALVES]
V R J 100 TCV 2 0
[STATUS]
V OPEN
[RULES]
RULE threshold
IF {premise}
THEN VALVE V STATUS IS CLOSED
[TIMES]
DURATION 0:01
HYDRAULIC TIMESTEP 0:01
REPORT TIMESTEP 0:01
RULE TIMESTEP 0:01
START CLOCKTIME 12 AM
[OPTIONS]
UNITS {units}
HEADLOSS H-W
QUALITY NONE
[END]
'''
# Values just inside/outside the native 0.001 input-unit tolerance band.
cases=[('BELOW',2.0005,True),('<',2.0005,True),('BELOW',2.002,False),
       ('ABOVE',1.9995,True),('>',1.9995,True),('ABOVE',1.998,False),
       ('<=',1.9995,False),('<=',1.998,True),('>=',2.0005,False),('>=',2.002,True),
       ('=',2.0005,True),('=',2.002,False),('<>',2.0005,False),('<>',2.002,True),
       ('BELOW',2.000009777930933,True)]
with tempfile.TemporaryDirectory(prefix='staci-rule-tolerance-') as tmp:
 root=Path(tmp);case=0
 def check(units,level,premise,closed):
  global case
  case+=1;work=root/str(case);work.mkdir();inp=work/'model.inp'
  inp.write_text(BASE.format(units=units,level=level,premise=premise))
  r=subprocess.run([str(binary),'-z',str(inp),'-o',str(work/'result')],cwd=work,capture_output=True,text=True,timeout=30)
  assert r.returncode==0,(units,level,premise,r.stderr)
  frames=[json.loads(l) for l in (work/'result-transport.jsonl').read_text().splitlines()][1:]
  assert frames[-1]['activation_time_s']==60 and all(f['converged'] for f in frames)
  assert frames[-1]['links']['V']['enabled']==(not closed),(units,level,premise,frames[-1]['links']['V'])
 for units in ('LPS','GPM'):
  for op,level,closed in cases:check(units,level,f'TANK T LEVEL {op} 2',closed)
 for variable in ('TIME','CLOCKTIME'):
  for op,closed in [('BELOW',False),('ABOVE',False),('<=',True),('>=',True)]:
   check('LPS',2,f'SYSTEM {variable} {op} 0:01',closed)
print('Numeric RULE tolerance: 30 SI/US threshold cases and 8 exact-time cases passed')
