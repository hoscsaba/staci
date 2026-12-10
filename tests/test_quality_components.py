"""Conservative component stepping: storage, zero-volume links, loops and diffusion."""
import argparse, copy, json, math, os, subprocess, tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);args=p.parse_args();binary=args.binary.resolve()
with tempfile.TemporaryDirectory(prefix='staci-components-') as tmp:
 r=Path(tmp);count=0
 def run(network, config=None, reference=False):
  global count
  count+=1;net=r/f'n{count}.inp';net.write_text(network+'\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[TIMES]\nDURATION 24:00\n[END]\n')
  c=dict(schema_version=4,inp_name=str(net),output_folder=str(r/f'o{count}'),case_type='tracer',mode='steady',tmax_s=200,dt_s=100,transport=dict(advection=True,dispersion=False),model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='C',value=100)],solver=dict(cells_per_pipe=4,max_step_s=20,temporal_error_control=True,relative_tolerance=0,absolute_tolerance=.002,spatial_adaptation=False))
  if config:
   for k,v in config.items():
    if k=='solver':c[k].update(v)
    else:c[k]=copy.deepcopy(v)
  if reference:c['solver'].update(temporal_controller='network_reference',node_coupling='global_reference',absolute_tolerance=.002)
  control=r/f'c{count}.json';control.write_text(json.dumps(c))
  env=os.environ.copy();env.pop('STACI_REFERENCE_MIXING',None);env.pop('STACI_REFERENCE_COMPONENTS',None);env['STACI_PROFILE_TRANSPORT']='1'
  q=subprocess.run([str(binary),'--quality',str(control),'--head-tolerance-m','1e-10','--mass-tolerance-kg-s','1e-12','--max-iterations','200'],cwd=r,env=env,capture_output=True,text=True,timeout=120)
  assert q.returncode==0,(count,q.stderr[-3000:])
  out=Path(c['output_folder']);rec=json.loads((out/'run.json').read_text());frames=[json.loads(l) for l in (out/'result-quality.jsonl').read_text().splitlines()][1:]
  cached_profile=json.loads((out/'transport-profile.json').read_text())
  env['STACI_REFERENCE_MIXING']='1'
  check=subprocess.run([str(binary),'--quality',str(control),'--head-tolerance-m','1e-10','--mass-tolerance-kg-s','1e-12','--max-iterations','200'],cwd=r,env=env,capture_output=True,text=True,timeout=120)
  assert check.returncode==0,check.stderr[-3000:]
  reference_frames=[json.loads(l) for l in (out/'result-quality.jsonl').read_text().splitlines()][1:]
  reference_record=json.loads((out/'run.json').read_text())
  reference_profile=json.loads((out/'transport-profile.json').read_text())
  assert frames==reference_frames,('Direct/identity mixing numerical mismatch',count)
  for key in ['pipe_steps','material_transfer','temporal_accepted_steps','temporal_rejected_steps','spatial_refinements','spatial_coarsenings']:
   assert rec[key]==reference_record[key],('Direct/identity mixing changed',key,count)
  env.pop('STACI_REFERENCE_MIXING',None);env['STACI_REFERENCE_COMPONENTS']='1'
  check=subprocess.run([str(binary),'--quality',str(control),'--head-tolerance-m','1e-10','--mass-tolerance-kg-s','1e-12','--max-iterations','200'],cwd=r,env=env,capture_output=True,text=True,timeout=120)
  assert check.returncode==0,check.stderr[-3000:]
  fresh_frames=[json.loads(l) for l in (out/'result-quality.jsonl').read_text().splitlines()][1:]
  fresh_record=json.loads((out/'run.json').read_text())
  assert frames==fresh_frames,('Reused/fresh component numerical mismatch',count)
  for key in ['pipe_steps','material_transfer','temporal_accepted_steps','temporal_rejected_steps','spatial_refinements','spatial_coarsenings','events','tank_substeps','reaction_cell_calls']:
   assert rec[key]==fresh_record[key],('Reused/fresh component changed',key,count)
  assert rec['component_cache_builds']+rec['component_cache_hits']==rec['component_windows']
  assert fresh_record['component_cache_hits']==0
  fresh_profile=json.loads((out/'transport-profile.json').read_text())
  assert cached_profile['mixing_counts']['sparse_factorizations']<=fresh_profile['mixing_counts']['sparse_factorizations']
  if count==1:
   assert cached_profile['mixing_counts']['weighted_solves']>0
   assert cached_profile['mixing_counts']['sparse_solves']<reference_profile['mixing_counts']['sparse_solves']
  if not reference:assert rec['pipe_local_windows']>0 and rec['network_fallback_windows']==0
  assert rec['temporal_max_accepted_scaled_error']<=1
  return rec,frames
 def compare(network,config=None,bound=1.):
  a,f=run(network,config);b,g=run(network,config,True)
  d=max(abs(x['nodes'][n]['C']-y['nodes'][n]['C']) for x,y in zip(f,g) for n in x['nodes']);assert d<bound,(d,bound)
  print('reference difference',d,'largest component pipes',a['largest_component_pipes'])
  return a,f
 valve='[JUNCTIONS]\nA 0 0\nB 0 0\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP1 R A 1 100 120 0 OPEN\nP2 B J 10 100 120 0 OPEN\n[VALVES]\nV A B 100 TCV 0 0'
 a,f=compare(valve,{'boundary_conditions':[dict(node_id='R',species='C',value=100,history=[[80,0]])]})
 # Local tolerance is a one-step defect, not a bound on accumulated error.
 # Tightening it must improve the transient comparison on the same fixed grid.
 _,fine=compare(valve,{'solver':{'absolute_tolerance':.0002},'boundary_conditions':[dict(node_id='R',species='C',value=100,history=[[80,0]])]},bound=.1)
 assert a['largest_component_pipes']==1
 # Valve interface consumes the exact signed amount exported by its upstream pipe.
 assert abs(a['material_transfer']['P1']['into_pipe_at_to'][0]+a['material_transfer']['P2']['into_pipe_at_from'][0])<1e-8
 tank='[RESERVOIRS]\nR 50\n[TANKS]\nT 0 10 0 20 1 0\n[PIPES]\nP R T 10000 50 120 0 OPEN'
 a,f=compare(tank,{'mode':'eps','node_initial_conditions':{'T':{'C':0}},'pipe_overrides':{'P':{'initial':{'C':100}}}})
 v0=f[0]['nodes']['T']['volume_m3'];v1=f[-1]['nodes']['T']['volume_m3'];ct=f[-1]['nodes']['T']['C'];assert abs(ct*v1-100*(v1-v0))<1e-7
 assert abs(ct*v1+a['material_transfer']['P']['into_pipe_at_to'][0])<1e-7
 # Pump drives a directed loop A -> B -> A; independent branch S stays local.
 cycle='[JUNCTIONS]\nA 0 1\nB 0 0\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nIN R A 100 100 120 0 OPEN\nRETURN B A 100 100 120 0 OPEN\nS R J 1000 100 120 0 OPEN\n[PUMPS]\nPU A B HEAD H\n[CURVES]\nH 0 1\nH 5 .5\nH 10 0'
 a,f=compare(cycle,{'tmax_s':100,'dt_s':100});assert a['largest_component_pipes']==1
 assert f[-1]['links']['RETURN']['transport_flow_m3s']>0
 diffusion='[JUNCTIONS]\nA 0 0\nB 0 0\nJ 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nC R A 1 100 120 0 CLOSED\nP1 A B 10 100 120 0 OPEN\nP2 B J 20 100 120 0 OPEN'
 cfg={'transport':dict(advection=False,dispersion=True),'model':dict(species=[dict(name='C',unit='%',storage='water_volume',initial=100,advection=True,dispersion_m2_s=.1)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),'pipe_overrides':{'P2':{'initial':{'C':0}}},'tmax_s':100,'dt_s':100,'boundary_conditions':[]}
 a,f=compare(diffusion,cfg,bound=.05);assert a['largest_component_pipes']==2
 assert abs(10*f[-1]['links']['P1']['mean']['C']+20*f[-1]['links']['P2']['mean']['C']-1000)<1e-8
 # Affine age coordinates remain common across components and hydraulic windows.
 model=dict(species=[dict(name='C',unit='s',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'1'},exchanges=[])
 a,f=compare(valve,{'case_type':'water_age','model':model,'boundary_conditions':[dict(node_id='R',species='C',value=0)]})
 for frame in f:
  values=[v['C'] for v in frame['nodes'].values()]+[v['mean']['C'] for v in frame['links'].values()]
  assert min(values)>=-1e-7 and max(values)<=frame['time_s']+1e-7
 # Affine chlorine and non-water storage must retain identical endpoint semantics.
 model=dict(species=[dict(name='C',unit='mg/L',storage='water_volume',initial=1,advection=True,dispersion_m2_s=0)],parameters={'k':dict(value=.01,unit='1/s')},rates={},reactions={'C':'-k*C'},exchanges=[])
 a,f=run(valve,{'case_type':'chlorine','model':model,'boundary_conditions':[dict(node_id='R',species='C',value=1,history=[[80,.5]])]})
 model['species'].append(dict(name='film',unit='mg/L',storage='biofilm_volume',initial=7,advection=False,dispersion_m2_s=0))
 model['reactions']['film']='0'
 a,f=run(valve,{'case_type':'multispecies','model':model,'boundary_conditions':[dict(node_id='R',species='C',value=1)]})
 for frame in f:
  assert all(v['mean']['film']==7 for v in frame['links'].values() if 'cells' in v)
 # Rebuild dependencies after an EPS flow reversal through a valve.
 reverse='[JUNCTIONS]\nA 0 0\nB 0 0\n[RESERVOIRS]\nR 50 H\nR2 45\n[PIPES]\nP1 R A 100 100 120 0 OPEN\nP2 B R2 100 100 120 0 OPEN\n[VALVES]\nV A B 100 TCV 0 0\n[PATTERNS]\nH 1 0.8 1.2\n[TIMES]\nPATTERN TIMESTEP 0:01'
 a,f=run(reverse,{'mode':'eps','tmax_s':180,'dt_s':60})
 flows=[frame['links']['P1']['transport_flow_m3s'] for frame in f]
 assert min(flows)<0<max(flows),flows
 assert a['component_cache_builds']>=2
 for frame in f:
  assert all(-1e-8<=v['mean']['C']<=100+1e-8 for v in frame['links'].values())
 # Changed magnitudes refresh interface weights without rebuilding the graph.
 a,f=run(reverse.replace('H 1 0.8 1.2','H 1 1.05 1.1'),{'mode':'eps','tmax_s':180,'dt_s':60})
 assert a['component_cache_builds']==1 and a['component_cache_hits']>=2
 assert abs(f[0]['links']['P1']['transport_flow_m3s']-f[2]['links']['P1']['transport_flow_m3s'])>1e-6
 # Cell coarsening/refinement refreshes cached cell and conductance buffers.
 a,f=run(valve,{'solver':{'spatial_adaptation':True,'spatial_interval_s':10}})
 assert a['spatial_refinements']+a['spatial_coarsenings']>0 and a['component_cache_hits']>0
 # Dispersion connectivity changes even when every advective transport flow is zero.
 closed_diff=diffusion+'\n[CONTROLS]\nLINK P1 CLOSED AT TIME 0:01\nLINK P1 OPEN AT TIME 0:02'
 changed=dict(cfg,mode='eps',tmax_s=180,dt_s=30)
 a,f=run(closed_diff,changed)
 assert a['component_cache_builds']>=3 and a['component_cache_hits']>0
 # General two-species reaction integrator in both a tank and stagnant pipes.
 model=dict(species=[dict(name=n,unit='mg/L',storage='water_volume',initial=v,advection=True,dispersion_m2_s=0) for n,v in [('A',1),('B',0)]],parameters={'k':dict(value=1,unit='1/s')},rates={},reactions={'A':'-k*A','B':'k*A'},exchanges=[])
 a,f=run(tank,{'case_type':'multispecies','model':model,'transport':dict(advection=False,dispersion=False),'boundary_conditions':[],'tmax_s':2,'dt_s':1,'solver':{'absolute_tolerance':1e-6}})
 for frame in f:
  vals=[frame['nodes']['T']]+[v['mean'] for v in frame['links'].values()]
  for v in vals:assert abs(v['A']+v['B']-1)<1e-8 and abs(v['A']-math.exp(-frame['time_s']))<1e-4
 # Unequal inflows with different prescribed concentrations: weighted mixing.
 merge='[JUNCTIONS]\nJ 0 0\nK 0 2\n[RESERVOIRS]\nR 50\nR2 50\n[PIPES]\nP1 R J 100 100 120 0 OPEN\nP2 R2 J 200 100 120 0 OPEN\nP3 J K 100 100 120 0 OPEN'
 a,f=run(merge,{'boundary_conditions':[dict(node_id='R',species='C',value=100),dict(node_id='R2',species='C',value=20)],'pipe_overrides':{'P1':{'initial':{'C':100}},'P2':{'initial':{'C':20}}}})
 for frame in f:
  q1=frame['links']['P1']['transport_flow_m3s'];q2=frame['links']['P2']['transport_flow_m3s']
  assert q1>0 and q2>0
  assert abs(frame['nodes']['J']['C']-(100*q1+20*q2)/(q1+q2))<1e-7
 print('PASS',count,'scenario runs, each compared to identity-matrix mixing and fresh components; conservation, feedback, dispersion, age, chlorine and non-water storage')
