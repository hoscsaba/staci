"""EPANET-style closed-link regularization without altering the input model."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);a=p.parse_args()
binary=str(a.binary.resolve())
base='''[JUNCTIONS]
A 10 1
X 15 0
Y 17 0
[RESERVOIRS]
R 50
[PIPES]
P R A 100 150 120 0 OPEN
Tail X Y 30 100 120 0 OPEN
[VALVES]
V A X 100 TCV 0 0
[STATUS]
V CLOSED
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci isolated hydraulic ') as temp:
 root=Path(temp)
 def run(label,text=base,expected=0,warn=True):
  work=root/label;work.mkdir();inp=work/'network.inp';inp.write_text(text)
  result=subprocess.run([binary,'-s',str(inp)],cwd=work,capture_output=True,text=True,timeout=60)
  assert result.returncode==expected,(label,result.returncode,result.stderr)
  assert inp.read_text()==text
  records=[json.loads(line) for line in (work/'staci-diagnostics.jsonl').read_text().splitlines()]
  warnings=[r for r in records if r.get('code')=='HYDRAULICS.ISOLATED_COMPONENT']
  if expected==0:
   assert bool(warnings)==warn,(label,records)
   if warn:
    assert all(r['severity']=='warning' and "'V'" in r['message'] for r in warnings)
    assert 'numerical reference values' in warnings[0]['message']
   data=json.loads(Path(str(inp)+'.hydraulics.json').read_text());assert data['converged']
   assert records[-1]['exit_code']==0
   for row in data['nodes'].values():assert math.isfinite(row['head_m']) and math.isfinite(row['pressure_m'])
   return data
  assert not Path(str(inp)+'.hydraulics.json').exists()
 for kind in ('TCV','PRV','PSV','PBV','FCV'):
  data=run(kind,base.replace('TCV 0',kind+' 10'))
  assert not data['links']['V']['enabled'] and abs(data['links']['V']['flow_m3s'])<1e-10
  for node in ('X','Y'):assert math.isclose(data['nodes'][node]['head_m'],data['nodes']['A']['head_m'],abs_tol=1e-5)
 pipe=base.replace('[VALVES]\nV A X 100 TCV 0 0','V A X 10 100 120 0 CLOSED')
 run('pipe',pipe)
 pump=base.replace('[VALVES]\nV A X 100 TCV 0 0','[PUMPS]\nV A X HEAD C\n[CURVES]\nC 5 20')
 run('pump',pump)
 run('power',base.replace('[VALVES]\nV A X 100 TCV 0 0','[PUMPS]\nV A X POWER 2'))
 demand=run('positive-demand',base.replace('X 15 0','X 15 1'))
 assert demand['nodes']['X']['pressure_m']<0
 assert math.isclose(demand['links']['V']['flow_m3s'],.001,abs_tol=1e-8)
 run('opened',base.replace('V CLOSED','V OPEN'),warn=False)
 run('supplied-both-sides',base.replace('[VALVES]','Bypass R Y 100 100 120 0 OPEN\n[VALVES]'),warn=False)
 run('physically-disconnected',base.replace('V A X 100 TCV 0 0','').replace('V CLOSED',''),expected=2)
print('Isolated hydraulic checks passed')
