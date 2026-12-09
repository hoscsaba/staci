"""Preserve pump STATUS order in hydraulic import and steady/EPS adapters."""
import argparse,json,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);binary=p.parse_args().binary.resolve()
BASE='''[JUNCTIONS]
J 0 1
[RESERVOIRS]
R 50
[PIPES]
B R J 100 100 120 0 OPEN
[PUMPS]
P R J HEAD C SPEED 0.8
[CURVES]
C 0 20
C 10 15
C 20 0
[STATUS]
{status}
[TIMES]
DURATION 1:00
HYDRAULIC TIMESTEP 0:30
REPORT TIMESTEP 0:30
[OPTIONS]
UNITS LPS
HEADLOSS H-W
QUALITY NONE
[END]
'''
cases=[('closed','P CLOSED',False,'closed'),('speed_closed','P 0.8\nP CLOSED',False,'closed'),('closed_speed','P CLOSED\nP 0.8',True,'speed'),('speed','P 0.8',True,'speed'),('zero','P 0',False,'closed'),('unit','P 1',True,'unit'),('zero_open','P 0\nP OPEN',True,'unit'),('speed_open','P 0.8\nP OPEN',True,'unit')]
with tempfile.TemporaryDirectory(prefix='staci-pump-status-') as tmp:
 root=Path(tmp);flows={}
 for name,status,enabled,group in cases:
  folder=root/name;folder.mkdir();inp=folder/'network.inp';text=BASE.format(status=status);inp.write_text(text)
  def run(args):
   r=subprocess.run([str(binary),*args],cwd=folder,capture_output=True,text=True,timeout=60)
   assert r.returncode==0,(name,args,r.stderr[-2000:]);assert inp.read_text()==text
  run(['-s',str(inp)])
  row=json.loads(Path(str(inp)+'.hydraulics.json').read_text())['links']['P']
  assert row['enabled']==enabled,(name,row)
  flows[(name,'hydraulic')]=row['flow_m3s']
  run(['-z',str(inp),'-o',str(folder/'eps')])
  frames=[json.loads(l) for l in (folder/'eps-transport.jsonl').read_text().splitlines()][1:]
  assert [f['activation_time_s'] for f in frames]==[0,1800,3600]
  assert all(f['converged'] and f['links']['P']['enabled']==enabled for f in frames)
  flows[(name,'eps')]=frames[0]['links']['P']['flow_m3s']
  control=folder/'quality.json';control.write_text(json.dumps(dict(schema_version=3,inp_name=str(inp),case_type='tracer',mode='steady',source_node='R',output_folder=str(folder/'quality'))))
  run(['--quality',str(control)])
  frame=json.loads((folder/'quality/result-quality.jsonl').read_text().splitlines()[-1])
  flows[(name,'quality')]=frame['links']['P']['transport_flow_m3s']
  for mode in ('hydraulic','eps','quality'):
   q=flows[(name,mode)]
   if enabled:assert q>1e-5,(name,mode,q)
   else:assert abs(q)<1e-10,(name,mode,q)
 for name,status,enabled,group in cases:
  for mode in ('hydraulic','eps','quality'):
   assert abs(flows[(name,mode)]-flows[(group,mode)])<1e-8,(name,mode,flows)
print('Pump initial STATUS order checks passed in hydraulic, EPS and steady quality modes')
