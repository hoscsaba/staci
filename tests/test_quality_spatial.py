import json,math,time,subprocess
from pathlib import Path
import argparse,tempfile
parser=argparse.ArgumentParser();parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--results',type=Path);args=parser.parse_args();workspace=tempfile.TemporaryDirectory(prefix='staci-spatial-');r=Path(workspace.name);binary=args.binary.resolve()
p=r/'net.inp';p.write_text('[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 10 100 120 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
base=dict(schema_version=4,inp_name=str(p),case_type='tracer',mode='steady',tmax_s=80,dt_s=80,transport=dict(advection=True,dispersion=False),solver=dict(cells_per_pipe=8,max_step_s=1,cfl=.8),model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='C',value=100,history=[[30,0]])])
rows=[]
for name,n,adapt in [('coarse',8,False),('fine',128,False),('adaptive',8,True),('smooth_fixed',128,False),('smooth_adaptive',128,True)]:
 c=json.loads(json.dumps(base));c['solver']['cells_per_pipe']=n;c['solver'].update(spatial_adaptation=adapt,spatial_min_cells=2,spatial_max_cells=128,spatial_interval_s=2,spatial_relative_tolerance=.001,spatial_absolute_tolerance=.01)
 if 'smooth' in name:c['model']['species'][0]['initial']=100;c['boundary_conditions'][0]['history']=[]
 c['output_folder']=str(r/name);j=r/(name+'.json');j.write_text(json.dumps(c));start=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(j)],cwd=r,capture_output=True,text=True,timeout=120);assert q.returncode==0,q.stderr[-1500:];elapsed=time.perf_counter()-start
 f=json.loads((r/name/'result-quality.jsonl').read_text().splitlines()[-1]);rec=json.loads((r/name/'run.json').read_text());v=f['links']['P'];vol=math.pi*.1**2/4*10;u=abs(v['transport_flow_m3s'])/(math.pi*.1**2/4);dx=10/len(v['cells']);err=0
 for k,cell in enumerate(v['cells']):
  a=k*dx;b=a+dx;lo=u*(80-30);hi=u*80;exact=100*max(0,min(b,hi)-max(a,lo))/dx if 'smooth' not in name else 100
  err+=abs(cell[0]-exact)*dx/10
 entry=rec['material_transfer']['P'];initial=100 if 'smooth' in name else 0
 assert abs(vol*(v['mean']['C']-initial)-entry['into_pipe_at_from'][0]-entry['into_pipe_at_to'][0])<1e-8
 assert rec['material_transfer_committed_time_s']==80
 rows.append(dict(case=name,error_L1=err,elapsed_s=elapsed,final_cells=len(v['cells']),steps=v['local_steps'],refined=rec['spatial_refinements'],coarsened=rec['spatial_coarsenings'],mass_defect=rec['spatial_max_remap_defect']))
assert rows[2]['error_L1']<rows[0]['error_L1']/4
assert rows[2]['error_L1']<rows[1]['error_L1']*2
assert rows[2]['refined']>0 and rows[4]['coarsened']>0
assert rows[4]['steps']<rows[3]['steps'] and rows[4]['error_L1']<1e-8
assert all(row['mass_defect']<1e-12 for row in rows)
# Spatially varying reaction with temporal rejection/rollback enabled.
c=json.loads(json.dumps(base));c.update(case_type='multispecies',tmax_s=2,dt_s=2,output_folder=str(r/'reaction'))
c['transport']['advection']=False
c['solver'].update(spatial_adaptation=True,spatial_min_cells=2,spatial_max_cells=32,spatial_interval_s=.25,spatial_relative_tolerance=.001,spatial_absolute_tolerance=1e-6,temporal_error_control=True,relative_tolerance=.001)
c['model']['species']=[dict(name=n,unit='mg/L',storage='water_volume',initial=v,advection=True,dispersion_m2_s=0) for n,v in [('A',1),('B',0)]]
c['model']['parameters']={'k':dict(value=1,unit='1/s')}
c['model']['reactions']={'A':'-k*(1+x/length)*A','B':'k*(1+x/length)*A'}
c['boundary_conditions']=[]
j=r/'reaction.json';j.write_text(json.dumps(c));start=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(j)],cwd=r,capture_output=True,text=True,timeout=120);assert q.returncode==0,q.stderr[-1500:]
f=json.loads((r/'reaction/result-quality.jsonl').read_text().splitlines()[-1]);rec=json.loads((r/'reaction/run.json').read_text())
assert rec['spatial_refinements']>0 and rec['temporal_accepted_steps']>0
assert max(abs(sum(cell)-1) for cell in f['links']['P']['cells'])<1e-8
expected=(math.exp(-2)-math.exp(-4))/2
err=abs(f['links']['P']['mean']['A']-expected);assert err<.005,err
rows.append(dict(case='reaction_temporal',elapsed_s=time.perf_counter()-start,mean_error=err,refined=rec['spatial_refinements'],conservation_error=max(abs(sum(cell)-1) for cell in f['links']['P']['cells'])))
# Odd initial counts must reach either requested minimum without losing mass.
def run_case(name,c):
 c['output_folder']=str(r/name);j=r/(name+'.json');j.write_text(json.dumps(c))
 q=subprocess.run([str(binary),'--quality',str(j)],cwd=r,capture_output=True,text=True,timeout=120)
 assert q.returncode==0,(name,q.stderr[-2000:])
 frames=[json.loads(line) for line in (r/name/'result-quality.jsonl').read_text().splitlines() if '"time_s"' in line]
 return frames,json.loads((r/name/'run.json').read_text())
for initial,minimum in [(5,2),(5,1),(10,1)]:
 c=json.loads(json.dumps(base));c.update(tmax_s=16,dt_s=1)
 c['model']['species'][0]['initial']=100;c['boundary_conditions'][0]['history']=[]
 c['solver'].update(cells_per_pipe=initial,spatial_adaptation=True,spatial_min_cells=minimum,spatial_max_cells=128,spatial_interval_s=1)
 frames,rec=run_case('odd_%d_%d'%(initial,minimum),c)
 counts=[len(f['links']['P']['cells']) for f in frames]
 assert counts[-1]==minimum,counts
 assert all(n==initial or n&(n-1)==0 for n in counts),counts
 assert all(abs(v[0]-100)<1e-10 for f in frames for v in f['links']['P']['cells'])
 assert rec['spatial_max_remap_defect']<1e-12
 rows.append(dict(case='odd_%d_%d'%(initial,minimum),cell_counts=counts,mass_defect=rec['spatial_max_remap_defect']))
# A single cell is a finite-volume mixing element, and can refine on a front.
c=json.loads(json.dumps(base));c.update(tmax_s=20,dt_s=1)
c['solver'].update(cells_per_pipe=1,spatial_adaptation=True,spatial_min_cells=1,spatial_max_cells=32,spatial_interval_s=.5,spatial_absolute_tolerance=.01)
frames,rec=run_case('single_refines',c)
assert rec['spatial_refinements']>0
assert all(len(f['links']['P']['cells'])&(len(f['links']['P']['cells'])-1)==0 for f in frames)
# Coarsen a nonuniform front from an odd grid and verify its open-system balance.
c=json.loads(json.dumps(base));c.update(tmax_s=12,dt_s=1)
c['solver'].update(cells_per_pipe=5,spatial_adaptation=True,spatial_min_cells=1,spatial_max_cells=8,spatial_interval_s=1,spatial_absolute_tolerance=1e6)
frames,rec=run_case('odd_nonuniform_mass',c)
assert any(max(v[0] for v in f['links']['P']['cells'])-min(v[0] for v in f['links']['P']['cells'])>1 for f in frames if len(f['links']['P']['cells'])>1)
v=frames[-1]['links']['P'];assert len(v['cells'])==1
ledger=rec['material_transfer']['P']
assert abs(math.pi*.1**2/4*10*v['mean']['C']-ledger['into_pipe_at_from'][0]-ledger['into_pipe_at_to'][0])<1e-10
assert rec['spatial_max_remap_defect']<1e-12
# Single-cell temporal convergence to the exact finite-volume CSTR solution.
errors=[]
for step in [1,.5]:
 c=json.loads(json.dumps(base));c.update(tmax_s=20,dt_s=20)
 c['solver']=dict(cells_per_pipe=1,max_step_s=step,cfl=.8,spatial_adaptation=False,temporal_error_control=False)
 frames,rec=run_case('single_cstr_'+str(step),c);v=frames[-1]['links']['P']
 tau=math.pi*.1**2/4*10/abs(v['transport_flow_m3s'])
 errors.append(abs(v['mean']['C']-100*(1-math.exp(-20/tau))))
assert errors[1]<.55*errors[0] and errors[1]<.1,errors
rows.append(dict(case='single_cstr',errors=errors))
# One-cell diffusion has TWO boundary faces: CFL loss is 4*A*D/L, not 3.
# Test scalar and vector paths at cfl=.95, where the old bound became negative.
pdiff=r/'diff.inp';pdiff.write_text('[RESERVOIRS]\nR 50\nS 50\n[PIPES]\nP R S 1 100 120 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
for number in [1,2]:
 c=json.loads(json.dumps(base));c.update(inp_name=str(pdiff),case_type='multispecies',tmax_s=4,dt_s=4)
 c['transport']=dict(advection=False,dispersion=True)
 c['solver']=dict(cells_per_pipe=1,max_step_s=100,cfl=.95,temporal_error_control=False,spatial_adaptation=False)
 names=['A','B'][:number]
 c['model']['species']=[dict(name=n,unit='mg/L',storage='water_volume',initial=100*(i+1),advection=False,dispersion_m2_s=.1) for i,n in enumerate(names)]
 c['model']['reactions']={n:'0' for n in names}
 c['boundary_conditions']=[dict(node_id=node,species=n,value=0) for node in ['R','S'] for n in names]
 frames,rec=run_case('single_diffusion_'+str(number),c);v=frames[-1]['links']['P']
 assert len(v['cells'])==1
 for i,n in enumerate(names):
  actual=v['mean'][n];assert 0<=actual<=100*(i+1),actual
  assert abs(actual-1.75*(i+1))<1e-8,actual
  ledger=rec['material_transfer']['P']
  assert abs(math.pi*.1**2/4*(actual-100*(i+1))-ledger['into_pipe_at_from'][i]-ledger['into_pipe_at_to'][i])<1e-10
 rows.append(dict(case='single_diffusion_'+str(number),final_mean=v['mean']))
if args.results:args.results.write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))
