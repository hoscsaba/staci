import argparse,json,math,subprocess,tempfile,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--results',type=Path);args=p.parse_args();binary=args.binary.resolve();rows=[]
with tempfile.TemporaryDirectory(prefix='staci-pipe-local-') as tmp:
 r=Path(tmp);net=r/'net.inp';network='[JUNCTIONS]\nA 0 0\nB 0 0\nC 0 0\nD 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP0 R A 1 100 120 0 OPEN\nP1 A B 10 100 120 0 OPEN\nP2 A C 100 100 120 0 OPEN\nP3 B D 10 100 120 0 OPEN\nP4 C D 100 100 120 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n';net.write_text(network)
 base=dict(schema_version=4,inp_name=str(net),output_folder='',case_type='tracer',mode='steady',tmax_s=30,dt_s=30,transport=dict(advection=True,dispersion=False),model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='C',value=100)],solver=dict(cells_per_pipe=4,max_step_s=20,temporal_error_control=True,relative_tolerance=.001,absolute_tolerance=.01,spatial_adaptation=False))
 def run(name,c):
  c=json.loads(json.dumps(c));c['output_folder']=str(r/name);path=r/(name+'.json');path.write_text(json.dumps(c));start=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(path),'--head-tolerance-m','1e-12','--mass-tolerance-kg-s','1e-14','--max-iterations','200'],capture_output=True,text=True,cwd=r,timeout=120);elapsed=time.perf_counter()-start;assert q.returncode==0,q.stderr[-1500:];rec=json.loads((r/name/'run.json').read_text());f=json.loads((r/name/'result-quality.jsonl').read_text().splitlines()[-1]);rows.append(dict(case=name,seconds=elapsed,local_windows=rec['pipe_local_windows'],fallback_windows=rec['network_fallback_windows'],accepted=rec['temporal_accepted_steps'],rejected=rec['temporal_rejected_steps'],pipe_steps={k:v['local_steps'] for k,v in f['links'].items()}));return rec,f
 a,f=run('local',base);assert a['pipe_local_windows']>0 and a['network_fallback_windows']==0 and a['temporal_rejected_steps']>0
 edges=[('P0','R','A',1),('P1','A','B',10),('P2','A','C',100),('P3','B','D',10),('P4','C','D',100)];balance={n:0 for n in ['R','A','B','C','D']}
 for link,u,v,length in edges:
  x=a['material_transfer'][link];fa=x['into_pipe_at_from'][0];fb=x['into_pipe_at_to'][0];mass=f['links'][link]['mean']['C']*math.pi*.1**2/4*length
  assert abs(mass-fa-fb)<1e-8,(link,mass,fa,fb)
  balance[u]-=fa;balance[v]-=fb
 for n in ['A','B','C']:assert abs(balance[n])<1e-7,(n,balance)
 assert len(set(rows[0]['pipe_steps'].values()))>1
 base['solver']['temporal_controller']='network_reference';b,g=run('reference',base)
 diff=max(abs(f['nodes'][n]['C']-g['nodes'][n]['C']) for n in f['nodes']);assert diff<1.,diff
 rows.append(dict(case='local_reference_difference',max_node_difference=diff))
 # Tight hydraulic tolerances above keep the orientation-induced flow roundoff
 # below the concentration comparison threshold after chain projection.
 # Reverse INP orientation changes no physical transport or ledger balance.
 net.write_text(network.replace('P1 A B','P1 B A'));base['solver']['temporal_controller']='pipe_local';a,h=run('reverse',base)
 assert max(abs(f['nodes'][n]['C']-h['nodes'][n]['C']) for n in f['nodes'])<1e-8
 # Dispersive and tank coupling use local dependency components.
 base['tmax_s']=1;base['dt_s']=1;base['transport']['dispersion']=True;base['model']['species'][0]['dispersion_m2_s']=.001
 a,_=run('dispersion',base);assert a['component_windows']>0 and a['network_fallback_windows']==0
 base['transport']['dispersion']=False
 net.write_text(network.replace('[OPTIONS]','[TANKS]\nT 0 10 0 20 10 0\n[OPTIONS]'))
 a,_=run('tank',base);assert a['component_windows']>0 and a['network_fallback_windows']==0
if args.results:args.results.write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))
