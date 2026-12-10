import json,time,subprocess,tempfile,statistics,argparse
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--results',type=Path,required=True);args=p.parse_args();binary=args.binary.resolve();rows=[]
with tempfile.TemporaryDirectory(prefix='staci-local-bench-') as tmp:
 r=Path(tmp);net=r/'net.inp';net.write_text('[JUNCTIONS]\n'+''.join(f'J{i} 0 1\n' for i in range(50))+'[RESERVOIRS]\nR 50\n[PIPES]\n'+''.join(f'P{i} R J{i} {1 if i==0 else 100} 100 120 0 OPEN\n' for i in range(50))+'[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
 base=dict(schema_version=4,inp_name=str(net),output_folder='',case_type='tracer',mode='steady',tmax_s=30,dt_s=30,transport=dict(advection=True,dispersion=False),model=dict(species=[dict(name='C',unit='%',storage='water_volume',initial=0,advection=True,dispersion_m2_s=0)],parameters={},rates={},reactions={'C':'0'},exchanges=[]),boundary_conditions=[dict(node_id='R',species='C',value=100)],solver=dict(cells_per_pipe=4,max_step_s=20,temporal_error_control=True,relative_tolerance=.001,absolute_tolerance=.01,spatial_adaptation=False))
 outputs={}
 for rep in range(3):
  for mode in (['pipe_local','network_reference'] if rep%2==0 else ['network_reference','pipe_local']):
   name=mode+str(rep);base['solver']['temporal_controller']=mode;base['output_folder']=str(r/name);path=r/(name+'.json');path.write_text(json.dumps(base));start=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(path)],capture_output=True,text=True,cwd=r,timeout=120);elapsed=time.perf_counter()-start;assert q.returncode==0,q.stderr[-1500:];rec=json.loads((r/name/'run.json').read_text());f=json.loads((r/name/'result-quality.jsonl').read_text().splitlines()[-1]);outputs[mode]=f;rows.append(dict(mode=mode,repeat=rep,wall_s=elapsed,pipe_steps=sum(v['local_steps'] for v in f['links'].values()),rejections=rec['temporal_rejected_steps']));print(rows[-1],flush=True)
 diff=max(abs(outputs['pipe_local']['nodes'][n]['C']-outputs['network_reference']['nodes'][n]['C']) for n in outputs['pipe_local']['nodes']);assert diff<.1,diff
 result=dict(description='50 independent advective pipes: one 1 m, 49 of 100 m; 30 s tracer, same four-cell grid and tolerances. Process-wall times include setup/output.',runs=rows,median_s={m:statistics.median(v['wall_s'] for v in rows if v['mode']==m) for m in outputs},max_node_difference=diff)
 args.results.write_text(json.dumps(result,indent=2));print(json.dumps(result['median_s']),diff)
