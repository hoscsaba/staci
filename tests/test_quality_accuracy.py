"""Per-species absolute accuracy defaults, validation and numerical propagation."""
import argparse,copy,json,subprocess,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--validator',type=Path,required=True);a=p.parse_args();binary=a.binary.resolve();validator=a.validator.resolve()
with tempfile.TemporaryDirectory(prefix='staci-accuracy-') as tmp:
 r=Path(tmp);inp=r/'net.inp';inp.write_text('[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 10 100 120 0 CLOSED\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
 units={'mg/L':.001,'mg/m3':1.,'kg/m3':1e-6,'mgDW/m3':1.,'s':60.,'%':.1,'1':.001}
 species=[dict(name='S'+str(i),unit=u,storage='water_volume',initial=1,advection=False) for i,u in enumerate(units)]
 cfg=dict(schema_version=4,inp_name=str(inp),output_folder=str(r/'out'),case_type='multispecies',mode='steady',tmax_s=1,dt_s=1,model=dict(species=species,parameters={},rates={},reactions={s['name']:'0' for s in species},exchanges=[]),transport=dict(advection=False,dispersion=False),boundary_conditions=[])
 def validate(c,valid=True):
  path=r/'control.json';path.write_text(json.dumps(c));q=subprocess.run([str(validator),str(path),'--json'],capture_output=True,text=True);x=json.loads(q.stdout);assert x['valid']==valid,(x,q.stderr);return x,path
 for unit,expected in units.items():
  cfg['model']['species']=[dict(name='S0',unit=unit,storage='water_volume',initial=1,advection=False)]
  cfg['model']['reactions']={'S0':'0'}
  x,path=validate(cfg);assert x['temporal_error_control'] and x['spatial_adaptation'];assert x['species'][0]['absolute_tolerance']==expected
 cfg['model']['species'][0]['unit']='mg/L'
 cfg['model']['species'][0]['absolute_tolerance']=.000123
 x,path=validate(cfg);assert x['species'][0]['absolute_tolerance']==.000123 and x['species'][0]['spatial_absolute_tolerance']==.000123
 q=subprocess.run([str(binary),'--quality',str(path)],capture_output=True,text=True,timeout=60);assert q.returncode==0,q.stderr
 rec=json.loads((r/'out/run.json').read_text());assert rec['resolved_accuracy']['S0']['absolute_tolerance']==.000123
 for invalid in [0,-1,'bad']:
  c=copy.deepcopy(cfg);c['model']['species'][0]['absolute_tolerance']=invalid;validate(c,False)
 # Independent components with different magnitudes and proportional tolerances.
 cfg['model']['species']=[dict(name='A',unit='mg/L',storage='water_volume',initial=1,advection=False,absolute_tolerance=1e-5),dict(name='B',unit='mg/L',storage='water_volume',initial=1000,advection=False,absolute_tolerance=.01)]
 cfg['model']['parameters']={'k':dict(value=1,unit='1/s')};cfg['model']['reactions']={'A':'-k*A','B':'-k*B'};cfg['output_folder']=str(r/'decay')
 _,path=validate(cfg);q=subprocess.run([str(binary),'--quality',str(path)],capture_output=True,text=True,timeout=60);assert q.returncode==0,q.stderr
 frame=json.loads((r/'decay/result-quality.jsonl').read_text().splitlines()[-1]);import math
 for av,bv in frame['links']['P']['cells']:
  assert abs(av-bv/1000)<1e-8 and abs(av-math.exp(-1))<2e-5,(av,bv)
 # A partial solver object must not silently disable grid adaptation.
 for kind,unit,rhs in [('tracer','%','0'),('water_age','s','1'),('chlorine','mg/L','0'),('multispecies','mg/L','0')]:
  for mode in ['steady','eps','equilibrium']:
   for options in [{},{'max_step_s':10},{'cells_per_pipe':4},{'relative_tolerance':.001}]:
    c=copy.deepcopy(cfg);c.update(case_type=kind,mode=mode,tmax_s=0 if mode=='equilibrium' else 1,solver=options)
    c['model']=dict(species=[dict(name='C',unit=unit,storage='water_volume',initial=0)],parameters={},rates={},reactions={'C':rhs},exchanges=[])
    x,_=validate(c);assert x['spatial_adaptation'],(kind,mode,options,x)
    assert x['species'][0]['spatial_absolute_tolerance']==units[unit]
    c['solver']['spatial_adaptation']=False;x,_=validate(c);assert not x['spatial_adaptation']
 print('PASS: automatic defaults, species overrides, invalid inputs, resolved output, unit-consistent reactions.')
