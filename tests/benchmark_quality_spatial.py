import json,time,subprocess,statistics
from pathlib import Path
import argparse,tempfile
parser=argparse.ArgumentParser();parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--results',type=Path,required=True);args=parser.parse_args();workspace=tempfile.TemporaryDirectory(prefix='staci-spatial-bench-');r=Path(workspace.name);binary=args.binary.resolve()
p=r/'network.inp';p.write_text('[JUNCTIONS]\n'+''.join(f'J{i} 0 {1 if i==50 else 0}\n' for i in range(1,51))+'[RESERVOIRS]\nR 100\n[PIPES]\n'+''.join(f'P{i} {"R" if i==1 else "J"+str(i-1)} J{i} 10 100 120 0 OPEN\n' for i in range(1,51))+'[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
base=json.loads((Path(__file__).resolve().parents[1]/'examples/quality/multispecies/spatial-tracer.json').read_text());base['boundary_conditions'][0]['node_id']='R';base.update(inp_name=str(p),tmax_s=3600,dt_s=3600);base['solver'].update(max_step_s=60,spatial_interval_s=30)
rows=[]
for repeat in range(3):
 for adapt in ([False,True] if repeat%2==0 else [True,False]):
  c=json.loads(json.dumps(base));name=f'{adapt}-{repeat}';c['output_folder']=str(r/name);c['solver']['spatial_adaptation']=adapt;j=r/(name+'.json');j.write_text(json.dumps(c));start=time.perf_counter();q=subprocess.run([str(binary),'--quality',str(j)],cwd=r,capture_output=True,text=True,timeout=120);elapsed=time.perf_counter()-start;assert q.returncode==0,q.stderr[-1000:]
  f=json.loads((r/name/'result-quality.jsonl').read_text().splitlines()[-1]);rec=json.loads((r/name/'run.json').read_text());err=max(abs(cell[0]-100) for link in f['links'].values() for cell in link['cells']);assert err<1e-8
  rows.append(dict(adaptive=adapt,repeat=repeat,elapsed_s=elapsed,steps=sum(link['local_steps'] for link in f['links'].values()),cells=sum(len(link['cells']) for link in f['links'].values()),error=err));print(rows[-1],flush=True)
result=dict(description='50 serial pipes, uniform tracer 100%, 3600 s. Process-wall times include hydraulics and output. Three alternating repeats.',runs=rows,median_s={str(a):statistics.median(v['elapsed_s'] for v in rows if v['adaptive']==a) for a in [False,True]});args.results.write_text(json.dumps(result,indent=2));print(result['median_s'])
