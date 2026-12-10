"""Transport-chain contraction: original output, conservation and safe exclusions."""
import argparse,copy,json,math,os,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);a=p.parse_args();binary=a.binary.resolve()
with tempfile.TemporaryDirectory(prefix='staci-chains-') as tmp:
 r=Path(tmp);counter=0
 def run(net,override=None,reference=False):
  global counter
  counter+=1;inp=r/f'{counter}.inp';inp.write_text(net+'\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
  c=dict(schema_version=4,inp_name=str(inp),output_folder=str(r/f'out{counter}'),case_type='tracer',mode='steady',tmax_s=100,dt_s=10,transport=dict(advection=True,dispersion=False),model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='C',value=100,history=[[30,0]])],solver=dict(cells_per_pipe=8,max_step_s=1,cfl=.8,spatial_adaptation=False,temporal_error_control=False))
  if override:
   for k,v in override.items():
    if k=='solver':c[k].update(v)
    else:c[k]=copy.deepcopy(v)
  path=r/f'{counter}.json';path.write_text(json.dumps(c));env=os.environ.copy();env.pop('STACI_REFERENCE_CHAINS',None)
  if reference:env['STACI_REFERENCE_CHAINS']='1'
  q=subprocess.run([str(binary),'--quality',str(path),'--head-tolerance-m','1e-10','--mass-tolerance-kg-s','1e-12','--max-iterations','200'],cwd=r,env=env,capture_output=True,text=True,timeout=120)
  assert q.returncode==0,(counter,q.stderr[-3000:])
  out=Path(c['output_folder']);frames=[json.loads(s) for s in (out/'result-quality.jsonl').read_text().splitlines()][1:];rec=json.loads((out/'run.json').read_text());return frames,rec
 chain='[JUNCTIONS]\nA 0 0\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP1 R A 2 100 120 0 OPEN\nP2 J A 6 100 120 0 OPEN'
 single='[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 8 100 120 0 OPEN'
 f,rec=run(chain);g,_=run(single)
 assert rec['transport_contraction']['chains']==1
 assert rec['transport_contraction']['transport_nodes']==2
 assert set(rec['material_transfer'])=={'P1','P2'} and set(rec['pipe_steps'])=={'P1','P2'}
 for x,y in zip(f,g):
  assert set(x['nodes'])=={'R','A','J'} and set(x['links'])=={'P1','P2'}
  assert abs(x['nodes']['J']['C']-y['nodes']['J']['C'])<1e-9
  reconstructed=x['links']['P1']['cells']+list(reversed(x['links']['P2']['cells']))
  assert max(abs(a[0]-b[0]) for a,b in zip(reconstructed,y['links']['P']['cells']))<1e-9
  assert x['links']['P2']['flow_m3s']<0
  assert abs(sum(v[0] for v in x['links']['P2']['cells'])/len(x['links']['P2']['cells'])-x['links']['P2']['mean']['C'])<1e-10
 area=math.pi*.1**2/4
 def balance(frames,record,lengths,initial=0):
  for name,length in lengths.items():
   entry=record['material_transfer'][name]
   mass=area*length*(frames[-1]['links'][name]['mean']['C']-initial)
   assert abs(mass-entry['into_pipe_at_from'][0]-entry['into_pipe_at_to'][0])<1e-8,(name,mass,entry)
  assert abs(record['material_transfer']['P1']['into_pipe_at_to'][0]+record['material_transfer']['P2']['into_pipe_at_to'][0])<1e-10
 balance(f,rec,{'P1':2,'P2':6})
 # Fractional old faces through one cell + adaptive remapping retain original mass.
 for opts in [{'cells_per_pipe':1},{'cells_per_pipe':5,'spatial_adaptation':True,'spatial_min_cells':1,'spatial_interval_s':1,'spatial_absolute_tolerance':1e6},{'cells_per_pipe':8,'temporal_error_control':True,'absolute_tolerance':.01}]:
  x,v=run(chain,{'solver':opts});balance(x,v,{'P1':2,'P2':6});assert v['transport_contraction']['chains']==1
 # Anchor pipe may itself be reversed; output orientation and original IDs survive.
 reverse=chain.replace('P1 R A','P1 A R').replace('P2 J A','P2 A J')
 x,v=run(reverse)
 assert v['transport_contraction']['chains']==1
 assert abs(x[-1]['nodes']['J']['C']-f[-1]['nodes']['J']['C'])<1e-9
 # A/B switch keeps all original transport elements.
 _,v=run(chain,reference=True);assert v['transport_contraction']['chains']==0 and v['transport_contraction']['transport_pipes']==2
 # Explicit physics and observation points must prevent contraction.
 for net,cfg in [(chain.replace('A 0 0','A 0 .1'),None),(chain.replace('6 100 120','6 125 120'),None),(chain.replace('6 100 120','6 100 110'),None),(chain,{'node_initial_conditions':{'A':{'C':0}}}),(chain,{'pipe_overrides':{'P2':{'initial':{'C':50}}}}),(chain+'\n[CONTROLS]\nLINK P1 CLOSED AT TIME 0:01',{'mode':'eps','tmax_s':120,'dt_s':30})]:
  _,v=run(net,cfg);assert v['transport_contraction']['chains']==0,(net,cfg)
 # EPS direction changes are screened over every hydraulic window, but allowed.
 eps='[JUNCTIONS]\nA 0 0\n[RESERVOIRS]\nR 50 H\nS 45\n[PIPES]\nP1 R A 20 100 120 0 OPEN\nP2 S A 60 100 120 0 OPEN\n[PATTERNS]\nH 1 .8 1.2\n[TIMES]\nDURATION 0:03\nPATTERN TIMESTEP 0:01\nHYDRAULIC TIMESTEP 0:01'
 x,v=run(eps,{'mode':'eps','tmax_s':180,'dt_s':30});assert v['transport_contraction']['chains']==1
 qs=[frame['links']['P1']['flow_m3s'] for frame in x];assert min(qs)<0<max(qs)
 balance(x,v,{'P1':20,'P2':60})
 # Pure diffusion: compare to the equivalent single-pipe finite-volume operator.
 model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=100,advection=False,dispersion_m2_s=.1)],parameters={},rates={},reactions={'C':'0'},exchanges=[])
 cfg={'transport':dict(advection=False,dispersion=True),'model':model,'boundary_conditions':[dict(node_id='R',species='C',value=0)],'tmax_s':20,'dt_s':10}
 x,v=run(chain,cfg);y,_=run(single,cfg);assert v['transport_contraction']['chains']==1
 assert abs(2*x[-1]['links']['P1']['mean']['C']+6*x[-1]['links']['P2']['mean']['C']-8*y[-1]['links']['P']['mean']['C'])<1e-8
 balance(x,v,{'P1':2,'P2':6},100)
 # Age/chlorine affine coordinates keep per-original-pipe transfer accounting.
 for kind,initial,rhs,unit,params,boundary in [('water_age',0,'1','s',{},0),('chlorine',1,'-k*C','mg/L',{'k':{'value':.01,'unit':'1/s'}},1)]:
  m=copy.deepcopy(model);m['species'][0].update(initial=initial,unit=unit,advection=True,dispersion_m2_s=0);m['parameters']=params;m['reactions']={'C':rhs}
  cfg={'case_type':kind,'model':m,'boundary_conditions':[dict(node_id='R',species='C',value=boundary)]}
  x,v=run(chain,cfg);y,_=run(single,cfg);assert v['transport_contraction']['chains']==1
  assert abs(x[-1]['nodes']['J']['C']-y[-1]['nodes']['J']['C'])<1e-8
  assert abs(v['material_transfer']['P1']['into_pipe_at_to'][0]+v['material_transfer']['P2']['into_pipe_at_to'][0])<1e-10
  for name,length in [('P1',2),('P2',6)]:
   physical=x[-1]['links'][name]['mean']['C'];coordinate=physical-100 if kind=='water_age' else physical*math.exp(1)
   entry=v['material_transfer'][name];assert abs(area*length*(coordinate-initial)-sum(entry[k][0] for k in ['into_pipe_at_from','into_pipe_at_to']))<1e-8
 # Unsupported nonlinear reaction remains on the existing general solver.
 m=copy.deepcopy(model);m['reactions']={'C':'-k*C*C'};m['parameters']={'k':{'value':.0001,'unit':'1/s'}};m['species'][0]['unit']='1'
 _,v=run(chain,{'case_type':'multispecies','model':m,'boundary_conditions':[]});assert v['transport_contraction']['fallback_reason']=='non_affine_reaction'
 # An inert multispecies chain conserves each species independently.
 m=copy.deepcopy(model);m['species'][0].update(initial=0,advection=True,dispersion_m2_s=0)
 m['species'].append(dict(m['species'][0],name='D',initial=0));m['reactions']={'C':'0','D':'0'}
 x,v=run(chain,{'case_type':'multispecies','model':m,'boundary_conditions':[dict(node_id='R',species='C',value=100),dict(node_id='R',species='D',value=20)]})
 assert v['transport_contraction']['chains']==1
 for name,length in [('P1',2),('P2',6)]:
  for i,species in enumerate(['C','D']):
   entry=v['material_transfer'][name]
   assert abs(area*length*x[-1]['links'][name]['mean'][species]-entry['into_pipe_at_from'][i]-entry['into_pipe_at_to'][i])<1e-8
 # A loop with a retained attachment node is not a series pipe.
 loop='[JUNCTIONS]\nA 0 1\nB 0 0\nC 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nIN R A 10 100 120 0 OPEN\nP1 A B 10 100 120 0 OPEN\nP2 B C 10 100 120 0 OPEN\nP3 C A 10 100 120 0 OPEN'
 _,v=run(loop);assert v['transport_contraction']['chains']==0
 # Storage endpoints survive projection; a tank is never an internal chain node.
 tank=chain.replace('J 0 1\n','').replace('[RESERVOIRS]','[TANKS]\nJ 0 10 0 100 100 0\n[RESERVOIRS]')
 x,v=run(tank,{'mode':'eps','tmax_s':10,'dt_s':5});assert v['transport_contraction']['chains']==1
 assert 'volume_m3' in x[-1]['nodes']['J']
 # EPANET keywords are case-insensitive, including exclusion metadata.
 _,v=run(chain.replace('OPEN','oPeN'));assert v['transport_contraction']['chains']==1
 _,v=run(chain+'\n[REACTIONS]\nbUlK P1 -1');assert v['transport_contraction']['chains']==0
 # A downstream tank fills during EPS: the whole-horizon screen must exclude
 # a candidate if one endpoint pipe becomes hydraulically disabled at its limit.
 small_tank=tank.replace('J 0 10 0 100 100 0','J 0 9 0 10 1 0')+'\n[TIMES]\nDURATION 0:02\nHYDRAULIC TIMESTEP 0:00:01'
 x,v=run(small_tank,{'mode':'eps','tmax_s':100,'dt_s':10})
 assert v['transport_contraction']['chains']==0 and v['transport_contraction']['hydraulic_exclusions']==1,v['transport_contraction']
 print('PASS: chain projection, orientation, original IDs, conservative ledgers, odd/adaptive cells, EPS reversal, diffusion, age, chlorine and safe exclusions;',counter,'runs')
