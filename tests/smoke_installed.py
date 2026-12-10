"""Exercise every installed CLI and a schema-4 solve from outside the build tree."""
import argparse,json,os,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--bin-dir',type=Path,required=True);p.add_argument('--source-dir',type=Path,required=True);a=p.parse_args()
bin_dir=a.bin_dir.resolve();source=a.source_dir.resolve();suffix='.exe' if os.name=='nt' else ''
with tempfile.TemporaryDirectory(prefix='staci-installed-') as tmp:
 work=Path(tmp)
 def run(name,*args):
  exe=bin_dir/(name+suffix);assert exe.is_file(),exe
  q=subprocess.run([str(exe),*map(str,args)],cwd=work,capture_output=True,text=True,timeout=120)
  assert q.returncode==0,(name,q.returncode,q.stdout[-1000:],q.stderr[-1000:])
  return q
 for name in ['staci_validate','staci_quality_validate','staci_flush','staci_calibrate','staci_split']:
  run(name,'--help')
 run('staci','-l',source/'tests/anytown_1med.spr')
 cfg=json.loads((source/'examples/quality/multispecies/chlorine.json').read_text())
 cfg.update(inp_name=str(source/'examples/quality/multispecies/network.inp'),output_folder=str(work/'output'),mode='equilibrium',tmax_s=0)
 path=work/'control.json';path.write_text(json.dumps(cfg))
 run('staci_validate',cfg['inp_name'],'--output',work/'validation')
 audit=json.loads(run('staci_quality_validate',path,'--json').stdout);assert audit['valid'] and audit['spatial_adaptation']
 run('staci','--quality',path)
 record=json.loads((work/'output/run.json').read_text());assert record['physical_time_steps']==0
 print('PASS: all six installed executables and adaptive schema-4 equilibrium')
