import json,math,subprocess,time
from pathlib import Path
import argparse,tempfile
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--results',type=Path);args=p.parse_args();workspace=tempfile.TemporaryDirectory(prefix='staci-temporal-');r=Path(workspace.name);binary=args.binary.resolve()
inp=r/'net.inp';inp.write_text('[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 10 100 120 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[TIMES]\nDURATION 0\n[END]\n')
base=dict(schema_version=4,inp_name=str(inp),output_folder='',case_type='multispecies',mode='steady',tmax_s=10,dt_s=10,transport=dict(advection=True,dispersion=False),solver=dict(spatial_adaptation=False,max_step_s=10,cfl=.8,cells_per_pipe=2,temporal_error_control=True,relative_tolerance=.001,absolute_tolerance=1e-8),model=dict(species=[dict(name=n,unit='mg/L',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0) for n in ['A','B']],parameters={'k':dict(value=.1,unit='1/s')},rates={},reactions={'A':'-k*A','B':'k*A'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='A',value=1),dict(node_id='R',species='B',value=0)])
def run(c,name):
 c=json.loads(json.dumps(c));c['output_folder']=str(r/name);p=r/(name+'.json');p.write_text(json.dumps(c));t=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(p)],cwd=r,capture_output=True,text=True,timeout=90);elapsed=time.perf_counter()-t;assert q.returncode==0,(name,q.stderr[-2000:]);f=[json.loads(l) for l in (r/name/'result-quality.jsonl').read_text().splitlines()][-1];rec=json.loads((r/name/'run.json').read_text());return f,rec,elapsed
# Exact semidiscrete two-cell upwind cascade, equal cell volumes, constant inlet.
rows=[]
for tol in [.01,.001,.0001]:
 base['solver']['relative_tolerance']=tol;f,rec,t=run(base,str(tol));q=abs(f['links']['P']['transport_flow_m3s']);lam=q/(math.pi*.1**2/4*10/2);rate=lam+.1;T=10
 A=[lam/rate*(1-math.exp(-rate*T)),(lam/rate)**2*(1-math.exp(-rate*T)*(1+rate*T))]
 total=[1-math.exp(-lam*T),1-math.exp(-lam*T)*(1+lam*T)];ref=[[A[i],total[i]-A[i]] for i in range(2)];err=max(abs(a-b) for v,w in zip(f['links']['P']['cells'],ref) for a,b in zip(v,w));rows.append(dict(tolerance=tol,max_error=err,elapsed_s=t,accepted=rec['temporal_accepted_steps'],rejected=rec['temporal_rejected_steps']));assert rec['temporal_max_accepted_scaled_error']<=1
assert rows[-1]['max_error']<rows[0]['max_error']/3,rows
assert rows[-1]['max_error']<.001,rows
assert all(row['rejected']>0 for row in rows)
base['solver']['temporal_error_control']=False
f,rec,t=run(base,'coupled_without_outer')
err=max(abs(a-b) for v,w in zip(f['links']['P']['cells'],ref) for a,b in zip(v,w))
rows.append(dict(case='coupled_without_outer',elapsed_s=t,max_error=err))
base['solver']['temporal_error_control']=True
# Stiff conservative exchange: A -> B, exact decay, no transport.
base['transport']['advection']=False;base['model']['species'][0]['initial']=1;base['model']['parameters']['k']['value']=1000;base['tmax_s']=1;base['dt_s']=1;base['boundary_conditions']=[];base['solver']['relative_tolerance']=1e-6
f,rec,t=run(base,'stiff');cells=f['links']['P']['cells'];assert all(abs(a)<1e-7 and abs(a+b-1)<1e-8 for a,b in cells),cells
rows.append(dict(case='stiff',elapsed_s=t,cells=cells,accepted=rec['temporal_accepted_steps'],rejected=rec['temporal_rejected_steps']))
# Nonlinear stiff decay, analytic solution; no scalar affine shortcut.
base['model']['parameters']['k']['value']=100
base['model']['reactions']={'A':'-k*A*A/Cref','B':'k*A*A/Cref'}
# k has concentration-dependent dimensions for this rate.
base['model']['parameters']['Cref']={'value':1,'unit':'mg/L'}
f,rec,t=run(base,'nonlinear');assert max(abs(cell[0]-1/101) for cell in f['links']['P']['cells'])<2e-6
rows.append(dict(case='nonlinear',elapsed_s=t,max_error=max(abs(cell[0]-1/101) for cell in f['links']['P']['cells'])))
# Same fixed grid with and without outer error control, reaction-only reference.
base['solver']['temporal_error_control']=False
f,rec,t=run(base,'reaction_only_baseline');rows.append(dict(case='reaction_only_without_outer',elapsed_s=t,max_error=max(abs(cell[0]-1/101) for cell in f['links']['P']['cells'])))
if args.results: args.results.write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))
