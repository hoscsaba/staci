"""The four advertised quality cases share complete schema-4 controls in both modes."""
import argparse,json,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--validator',type=Path,required=True);p.add_argument('--source-dir',type=Path,required=True);a=p.parse_args()
d=a.source_dir.resolve()/'examples/quality/multispecies';validator=a.validator.resolve()
with tempfile.TemporaryDirectory(prefix='staci-example-controls-') as tmp:
 for name in ['tracer','water_age','chlorine','thesis-2-6']:
  eps=json.loads((d/(name+'.json')).read_text());eq=json.loads((d/(name+'-equilibrium.json')).read_text())
  assert eps['schema_version']==eq['schema_version']==4
  assert {k for k in eps if eps[k]!=eq[k]}=={'mode','tmax_s','output_folder'}
  for suffix in ['', '-equilibrium']:
   path=d/(name+suffix+'.json')
   proc=subprocess.run([str(validator),str(path),'--json'],cwd=tmp,capture_output=True,text=True,timeout=30)
   audit=json.loads(proc.stdout);assert proc.returncode==0 and audit['valid'],(path,audit)
   assert audit['spatial_adaptation'],(path,audit)
   assert not audit['simulation_performed']
 print('PASS: eight common-format controls, matching model/boundaries, adaptive defaults, independent working directory')
