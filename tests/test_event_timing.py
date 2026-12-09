"""EPS event timing: off-grid controls, pattern/report boundaries and rounded tank limits."""
import argparse,json,math,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--library',type=Path)
args=p.parse_args();binary=args.binary.resolve()
def native(inp,work):
 import ctypes as c
 api=c.CDLL(str(args.library));P=c.c_void_p;I=c.c_int;L=c.c_long;D=c.c_double
 signatures={'EN_createproject':[c.POINTER(P)],'EN_deleteproject':[P],'EN_open':[P,c.c_char_p,c.c_char_p,c.c_char_p],'EN_close':[P],'EN_openH':[P],'EN_initH':[P,I],'EN_runH':[P,c.POINTER(L)],'EN_nextH':[P,c.POINTER(L)],'EN_closeH':[P],'EN_getnodeindex':[P,c.c_char_p,c.POINTER(I)],'EN_getnodevalue':[P,I,I,c.POINTER(D)],'EN_setoption':[P,I,D]}
 for name,types in signatures.items():getattr(api,name).argtypes=types;getattr(api,name).restype=I
 def call(name,*a):
  code=getattr(api,name)(*a);assert code<100,(name,code)
 project=P();call('EN_createproject',c.byref(project));frames=[]
 try:
  call('EN_open',project,str(inp).encode(),str(work/'native.rpt').encode(),b'')
  call('EN_setoption',project,1,1e-8)
  call('EN_openH',project);call('EN_initH',project,0)
  tank=I();has_tank='[TANKS]' in inp.read_text()
  if has_tank:call('EN_getnodeindex',project,b'T',c.byref(tank))
  while True:
   t=L();call('EN_runH',project,c.byref(t));head=D()
   if has_tank:call('EN_getnodevalue',project,tank.value,10,c.byref(head))
   frames.append((t.value,head.value if has_tank else None))
   step=L();call('EN_nextH',project,c.byref(step))
   if not step.value:break
  call('EN_closeH',project);call('EN_close',project)
 finally:call('EN_deleteproject',project)
 return frames
with tempfile.TemporaryDirectory(prefix='staci-event-timing-') as tmp:
 root=Path(tmp);counter=0
 def run(text):
  global counter
  counter+=1;work=root/str(counter);work.mkdir();inp=work/'model.inp';inp.write_text(text)
  r=subprocess.run([str(binary),'-z',str(inp),'-o',str(work/'result')],cwd=work,capture_output=True,text=True,timeout=30)
  assert r.returncode==0,(r.stdout[-3000:],r.stderr)
  frames=[json.loads(l) for l in (work/'result-transport.jsonl').read_text().splitlines()][1:]
  assert all(f['converged'] for f in frames)
  if args.library:
   reference=native(inp,work)
   assert [f['activation_time_s'] for f in frames]==[t for t,h in reference],(counter,[f['activation_time_s'] for f in frames],reference)
   for f,(t,h) in zip(frames,reference):
    if h is not None:assert abs(f['nodes']['T']['level_m']-h)<2e-5,(counter,t,f['nodes']['T']['level_m'],h)
  return frames
 base='''[JUNCTIONS]
J 0 1
[RESERVOIRS]
R 50
[PIPES]
P R J 100 100 120 0 OPEN
[VALVES]
V R J 100 TCV 2 0
[CONTROLS]
LINK V CLOSED AT TIME 0:03
[TIMES]
DURATION 0:40
HYDRAULIC TIMESTEP 0:10
PATTERN TIMESTEP 0:20
REPORT TIMESTEP 0:30
{extra}
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
 for extra,expected in [('',[0,180,780,1200,1800,2400]),('PATTERN START 0:05',[0,180,780,1200,1800,2400]),('REPORT START 0:05',[0,180,780,1200,1800,2400])]:
  f=run(base.format(extra=extra));assert [x['activation_time_s'] for x in f]==expected,([x['activation_time_s'] for x in f],expected)
 extended=base.format(extra='PATTERN START 0:25').replace('HYDRAULIC TIMESTEP 0:10','HYDRAULIC TIMESTEP 0:40').replace('DURATION 0:40','DURATION 1:00')
 frames=run(extended)
 assert [f['activation_time_s'] for f in frames]==[0,180,1380,1800,3000,3600]
 tank='''[JUNCTIONS]
J 0 0
[RESERVOIRS]
R {head}
[TANKS]
T 0 1 {minimum} {maximum} 10 0 {curveid}
[PIPES]
P R T 100 100 120 0 OPEN
B R J 100 100 120 0 OPEN
{curves}
{rules}
[TIMES]
DURATION 0:10
HYDRAULIC TIMESTEP 0:10
REPORT TIMESTEP 0:10
RULE TIMESTEP 0:01
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
 for curved in (False,True):
  for rules in ('','[RULES]\nRULE inert\nIF SYSTEM TIME ABOVE 99\nTHEN LINK P STATUS IS CLOSED'):
   for filling in (False,True):
    area=100 if curved else math.pi*10**2/4
    opts=dict(head=20 if filling else 0,minimum=0,maximum=20,curveid='C' if curved else '',curves='[CURVES]\nC 0 0\nC 20 2000' if curved else '',rules=rules)
    initial=run(tank.format(**opts))[0];q=initial['nodes']['T']['demand_m3s'];assert (q>0)==filling
    seconds=120.4 if filling else 120.6
    limit=1+q*seconds/area;opts['maximum' if filling else 'minimum']=limit
    frames=run(tank.format(**opts));event=frames[1]
    assert event['activation_time_s']==round(seconds),(filling,curved,event['activation_time_s'])
    assert not event['links']['P']['enabled'],(filling,curved,event)
    assert abs(event['nodes']['T']['level_m']-limit)<=abs(q)/area+1e-8
    if filling:assert abs(event['nodes']['T']['level_m']-limit)<1e-9
 for curved in (False,True):
  opts=dict(head='20 RP',minimum=0,maximum=1.03,curveid='C' if curved else '',curves='[CURVES]\nC 0 0\nC 20 2000' if curved else '',rules='[PATTERNS]\nRP 1 0')
  text=tank.format(**opts).replace('DURATION 0:10','DURATION 0:20').replace('HYDRAULIC TIMESTEP 0:10','HYDRAULIC TIMESTEP 0:10\nPATTERN TIMESTEP 0:10')
  frames=run(text)
  assert any(not f['links']['P']['enabled'] for f in frames if 0<f['activation_time_s']<600)
  reversal=next(f for f in frames if f['activation_time_s']==600)
  assert reversal['links']['P']['enabled'] and reversal['links']['P']['flow_m3s']<0
print('Event timing: 4 off-grid schedules, 8 rounded tank-limit cases and 2 reopening cases passed')
