#!/usr/bin/env python3
import copy,json,math,subprocess,tempfile,sys
from pathlib import Path
binary=Path(sys.argv[1]).resolve(); validator=binary.with_name('staci_quality_validate');count=0
with tempfile.TemporaryDirectory(prefix='staci-equilibrium-') as tmp:
 root=Path(tmp)
 def inp(name,body):
  p=root/(name+'.inp');p.write_text(body+'\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[TIMES]\nDURATION 0\n[END]\n');return p
 network=inp('pipe','[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 100 100 120 0 OPEN')
 closed=inp('closed','[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 10 100 120 0 CLOSED')
 def base(n=1,net=network):
  return dict(schema_version=4,inp_name=str(net),mode='equilibrium',case_type='multispecies',output_folder='',transport={'advection':True,'dispersion':False},solver={'cells_per_pipe':4,'spatial_adaptation':False},model={'species':[dict(name=f'C{i}',unit='mg/m3',storage='water_volume',initial=.5,advection=True,dispersion_m2_s=0) for i in range(n)],'parameters':{},'rates':{},'reactions':{f'C{i}':'0' for i in range(n)},'exchanges':[]},boundary_conditions=[dict(node_id='R',species=f'C{i}',value=i+1) for i in range(n)])
 def run(cfg,valid=True,success=True):
  global count
  count+=1;p=root/str(count);p.mkdir();cfg=copy.deepcopy(cfg);cfg['output_folder']=str(p/'out');f=p/'control.json';f.write_text(json.dumps(cfg))
  v=subprocess.run([str(validator),str(f),'--json'],capture_output=True,text=True,timeout=30);report=json.loads(v.stdout);assert report['valid']==valid,(report,cfg)
  assert not (p/'out').exists()
  if not valid:return
  assert report['quality_mode']=='equilibrium'
  assert not report['temporal_error_control']
  assert report['spatial_adaptation']==cfg.get('solver',{}).get('spatial_adaptation',False)
  proc=subprocess.run([str(binary),'--quality',str(f)],capture_output=True,text=True,timeout=90,cwd=p)
  assert (p/'out/run.json').exists(),(proc.stdout,proc.stderr)
  record=json.loads((p/'out/run.json').read_text());assert (proc.returncode==0)==success,(proc.stderr,record)
  if not success:assert record['status']=='failed';return record
  assert record['quality_mode']=='equilibrium' and record['physical_time_steps']==0
  assert record['scaled_residual_inf']<=record['residual_tolerance']
  lines=(p/'out/result-quality.jsonl').read_text().splitlines();assert len(lines)==2
  return json.loads(lines[1]),record
 for n in [1,3,7]:
  f,r=run(base(n));assert all(abs(f['nodes']['J'][f'C{i}']-i-1)<1e-8 for i in range(n))
 # Local nonlinear positive equilibrium in a disconnected pipe (generic n=2).
 j=base(2,closed);j['model']['parameters']={'k':{'value':.1,'unit':'1/s'},'a':{'value':2,'unit':'mg/m3'}};j['model']['reactions']={'C0':'k*(a-C0)','C1':'k*(C0-C1*C1/a)'}
 f,r=run(j);assert max(abs(x-2) for x in f['links']['P']['mean'].values())<1e-7
 # Grid convergence for stationary first-order chemical attenuation.
 errors=[]
 for n in [2,8,32]:
  j=base();j['solver']['cells_per_pipe']=n;j['model']['parameters']={'k':{'value':-.001,'unit':'1/s'}};j['model']['reactions']['C0']='k*C0'
  f,r=run(j);tau=math.pi*.1**2/4*100/.001;v=f['nodes']['J']['C0'];expected=(1+.001*tau/n)**(-n);assert abs(v-expected)<1e-8;(errors.append(abs(v-math.exp(-.001*tau))))
 assert errors[2]<errors[1]<errors[0],errors
 # Water age direct balance; stagnant age has no finite equilibrium.
 j=base();j['model']['species'][0]['unit']='s';j['model']['species'][0]['initial']=0;j['model']['reactions']['C0']='1';j['boundary_conditions'][0]['value']=0
 f,r=run(j);assert abs(f['nodes']['J']['C0']-math.pi*.1**2/4*100/.001)<1e-5
 j['inp_name']=str(closed);run(j,success=False)
 # Frozen equilibrium cannot accept time forcing.
 j=base();j['boundary_conditions'][0]['history']=[[1,2]];run(j,valid=False)
 j=base();j['model']['species'][0]['unit']='s';j['model']['parameters']={'tau':{'value':1,'unit':'s'}};j['model']['reactions']['C0']='t/tau';run(j,valid=False)
 j=base();j['equilibrium']={'initial_guess':{'missing':1}};run(j,valid=False)
 j=base();j['equilibrium']={'max_iterations':0};run(j,valid=False)
 # Coupled bulk/film exchange, reflecting ends, decay stabilises both.
 j=base(2,closed);j['model']['species'][1].update(storage='biofilm_volume',advection=False);j['boundary_conditions']=j['boundary_conditions'][:1]
 j['model']['parameters']={'k':{'value':.01,'unit':'1/s'},'a':{'value':3,'unit':'mg/m3'},'kl':{'value':.001,'unit':'m/s'},'Lf':{'value':.001,'unit':'m'}}
 j['model']['rates']={'flux':'kl*(C0-C1)'};j['model']['reactions']={'C0':'k*(a-C0)','C1':'k*(a-C1)'};j['model']['exchanges']=[dict(bulk='C0',film='C1',flux='flux',thickness_parameter='Lf')]
 f,r=run(j);assert all(abs(v-3)<1e-7 for v in f['links']['P']['mean'].values())
 # Dispersion equilibrates a closed two-pipe network with uniform relaxation.
 net=inp('diffusion','[JUNCTIONS]\nA 0 0\nB 0 0\nC 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nCLOSE R A 1 100 120 0 CLOSED\nP1 A B 10 100 120 0 OPEN\nP2 B C 20 100 120 0 OPEN')
 j=base(net=net);j['transport']={'advection':False,'dispersion':True};j['model']['species'][0]['dispersion_m2_s']=.1;j['model']['parameters']={'k':{'value':.01,'unit':'1/s'},'a':{'value':2,'unit':'mg/m3'}};j['model']['reactions']['C0']='k*(a-C0)'
 f,r=run(j);assert all(abs(f['links'][p]['mean']['C0']-2)<1e-7 for p in ['P1','P2'])
 # Nonuniform pure diffusion: exact linear cell-centre profile between reservoirs.
 diff=inp('diffusion_gradient','[RESERVOIRS]\nR 50\nR2 49\n[PIPES]\nP R R2 100 100 120 0 OPEN')
 j=base(net=diff);j['transport']={'advection':False,'dispersion':True};j['solver']['cells_per_pipe']=8;j['model']['species'][0]['dispersion_m2_s']=.1;j['boundary_conditions']=[dict(node_id='R',species='C0',value=0),dict(node_id='R2',species='C0',value=1)]
 f,r=run(j);assert max(abs(cell[0]-(k+.5)/8) for k,cell in enumerate(f['links']['P']['cells']))<1e-8
 # Zero-volume valve and pump-driven cyclic mixing use the same stationary graph.
 valve=inp('valve','[JUNCTIONS]\nA 0 0\nB 0 0\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP1 R A 1 100 120 0 OPEN\nP2 B J 10 100 120 0 OPEN\n[VALVES]\nV A B 100 TCV 0 0')
 f,r=run(base(3,valve));assert abs(f['nodes']['J']['C2']-3)<1e-8
 cycle=inp('cycle','[JUNCTIONS]\nA 0 1\nB 0 0\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nIN R A 100 100 120 0 OPEN\nRETURN B A 100 100 120 0 OPEN\nS R J 1000 100 120 0 OPEN\n[PUMPS]\nPU A B HEAD H\n[CURVES]\nH 0 1\nH 5 .5\nH 10 0')
 f,r=run(base(2,cycle));assert abs(f['nodes']['B']['C1']-2)<1e-8
 # Balanced reacting tank, versus its analytical CSTR balance.
 tank=inp('tank','[RESERVOIRS]\nR 50\nR2 30\n[TANKS]\nT 30 10 0 20 1 0\n[PIPES]\nP1 R T 100 100 120 0 OPEN\nP2 T R2 100 100 120 0 OPEN')
 j=base(net=tank);j['equilibrium']={'tank_mode':'mixed_storage'};j['model']['parameters']={'k':{'value':-.001,'unit':'1/s'}};j['model']['reactions']['C0']='k*C0'
 f,r=run(j);q=abs(f['links']['P1']['transport_flow_m3s']);v=f['nodes']['T']['volume_m3'];ci=f['links']['P1']['cells'][-1][0];assert abs(f['nodes']['T']['C0']-q*ci/(q+.001*v))<1e-8
 unbalanced=inp('unbalanced','[RESERVOIRS]\nR 50\n[TANKS]\nT 0 10 0 20 1 0\n[PIPES]\nP R T 100 100 120 0 OPEN');j=base(net=unbalanced);j['equilibrium']={'tank_mode':'mixed_storage'};run(j,success=False)
 # Positive nonlinear branch and long-time transient agree in a closed reactor.
 j=base(2,closed);j['model']['parameters']={'k':{'value':.1,'unit':'1/s'},'a':{'value':2,'unit':'mg/m3'}};j['model']['reactions']={'C0':'k*C0*(1-C0/a)','C1':'k*(C0-C1)'};j['equilibrium']={'initial_guess':{'C0':3,'C1':3}}
 f,r=run(j);assert max(abs(x-2) for x in f['links']['P']['mean'].values())<1e-7
 p=root/'transient';p.mkdir();j.pop('equilibrium');j.update(mode='steady',tmax_s=500,dt_s=500,output_folder=str(p/'out'));control=p/'control.json';control.write_text(json.dumps(j));proc=subprocess.run([str(binary),'--quality',str(control)],cwd=p,capture_output=True,text=True,timeout=90);assert proc.returncode==0,proc.stderr
 final=json.loads((p/'out/result-quality.jsonl').read_text().splitlines()[-1]);assert max(abs(final['links']['P']['mean'][n]-f['links']['P']['mean'][n]) for n in ['C0','C1'])<2e-6
 # An equilibrium outside the nonnegative domain must not be reported as solved.
 j=base(net=closed);j['model']['parameters']={'k':{'value':1,'unit':'1/s'},'a':{'value':1,'unit':'mg/m3'}};j['model']['reactions']['C0']='-k*(a+C0)';run(j,success=False)
 # Stationary two-grid refinement: tighter tolerance reduces analytical error.
 errors=[];sizes=[]
 for tol in [.03,.005]:
  j=base();j['solver'].update(cells_per_pipe=1,spatial_adaptation=True,spatial_absolute_tolerance=tol,spatial_relative_tolerance=0,spatial_max_cells=256)
  j['model']['parameters']={'k':{'value':-.001,'unit':'1/s'}};j['model']['reactions']['C0']='k*C0'
  f,r=run(j);assert r['spatial_converged'];assert r['spatial_max_mean_remap_defect']<1e-12
  sizes.append(len(f['links']['P']['cells']));errors.append(abs(f['nodes']['J']['C0']-math.exp(-.001*math.pi*.1**2/4*100/.001)))
 assert sizes[1]>sizes[0]>1 and errors[1]<errors[0],(sizes,errors)
 # Constant tracer does not refine, while an unresolved cell cap reports a warning.
 j=base(3);j['solver'].update(cells_per_pipe=1,spatial_adaptation=True)
 f,r=run(j);assert r['spatial_converged'] and len(f['links']['P']['cells'])==1
 j=base();j['solver'].update(cells_per_pipe=1,spatial_adaptation=True,spatial_max_cells=1,spatial_absolute_tolerance=1e-6)
 j['model']['parameters']={'k':{'value':-.001,'unit':'1/s'}};j['model']['reactions']['C0']='k*C0'
 f,r=run(j);assert not r['spatial_converged'] and r['spatial_limit_hits']==1
 assert any(w['code']=='EQUILIBRIUM.SPATIAL_LIMIT' for w in r['warnings'])
 # A nonuniform diffusive profile also requests refinement; odd starts remap conservatively.
 j=base(net=diff);j['transport']={'advection':False,'dispersion':True};j['model']['species'][0]['dispersion_m2_s']=.1
 j['boundary_conditions']=[dict(node_id='R',species='C0',value=0),dict(node_id='R2',species='C0',value=1)]
 j['solver'].update(cells_per_pipe=3,spatial_adaptation=True,spatial_absolute_tolerance=.03,spatial_relative_tolerance=0,spatial_max_cells=64)
 f,r=run(j);assert r['spatial_converged'] and len(f['links']['P']['cells'])>3 and r['spatial_max_mean_remap_defect']<1e-12
 j=base();j['equilibrium']={'max_refinement_rounds':-1};run(j,valid=False)
 # Refinement is selective: a nonreacting parallel pipe remains one cell.
 parallel=inp('parallel','[JUNCTIONS]\nJ 0 1\nK 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 100 100 120 0 OPEN\nZERO R K 100 100 120 0 OPEN')
 j=base(net=parallel);j['solver'].update(cells_per_pipe=1,spatial_adaptation=True,spatial_absolute_tolerance=.01,spatial_relative_tolerance=0,spatial_max_cells=128)
 j['model']['parameters']={'k':{'value':-.001,'unit':'1/s'}};j['model']['reactions']['C0']='k*C0'
 j['pipe_overrides']={'ZERO':{'parameters':{'k':{'value':0,'unit':'1/s'}}}}
 f,r=run(j);assert r['spatial_converged'] and len(f['links']['ZERO']['cells'])==1 and len(f['links']['P']['cells'])>1
 # Reload full nonuniform profiles, not pipe means, with validated schema/geometry.
 seed=r['control']['output_folder']+'/result-quality.jsonl'
 j['equilibrium']={'initial_state':seed};f2,r2=run(j)
 assert r2['refinement_history'][0]['nonlinear_iterations']==0
 assert f2['links']['P']['cells']==f['links']['P']['cells']
 j['model']['species'][0]['unit']='mg/L';run(j,valid=False)
 # Coupled nonlinear bulk/film refinement agrees with a fine fixed grid.
 j=base(2);j['model']['species'][1].update(storage='biofilm_volume',advection=False)
 j['boundary_conditions']=j['boundary_conditions'][:1]
 j['model']['parameters']={'k':{'value':.001,'unit':'1/s'},'a':{'value':1,'unit':'mg/m3'},'kl':{'value':1e-6,'unit':'m/s'},'Lf':{'value':.001,'unit':'m'}}
 j['model']['rates']={'flux':'kl*(C0-C1)'};j['model']['reactions']={'C0':'0','C1':'-k*C1*C1/a'}
 j['model']['exchanges']=[dict(bulk='C0',film='C1',flux='flux',thickness_parameter='Lf')]
 j['solver'].update(cells_per_pipe=1,spatial_adaptation=True,spatial_absolute_tolerance=.001,spatial_relative_tolerance=0,spatial_max_cells=128)
 adaptive,ar=run(j);assert ar['spatial_converged']
 j['solver'].update(cells_per_pipe=128,spatial_adaptation=False);fine,fr=run(j)
 assert abs(adaptive['nodes']['J']['C0']-fine['nodes']['J']['C0'])<.002
 for b,w in adaptive['links']['P']['cells']:assert abs((b-w)-w*w)<1e-7
print('PASS',count,'equilibrium cases')
