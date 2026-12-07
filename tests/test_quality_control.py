#!/usr/bin/env python3
"""Schema 3 quality controls, analytic decay, held EPS state and partial tank limits."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
from test_tracer_modes import BASE, section

def run(binary, work, cfg, name, expected=0):
    cfg=dict(cfg, output_folder='results/'+name)
    path=work/(name+'.json');path.write_text(json.dumps(cfg))
    process=subprocess.run([str(binary),'--quality',str(path)],cwd=work.parent,
        capture_output=True,text=True,timeout=180)
    assert process.returncode==expected,(name,process.returncode,process.stdout[-800:],process.stderr[-2500:])
    if expected in (1,2):return process
    output=work/'results'/name
    record=json.loads((output/'run.json').read_text())
    assert record['status']==('partial' if expected==3 else 'complete'),record
    data=[json.loads(line) for line in (output/'result-quality.jsonl').read_text().splitlines()]
    return data[0],data[1:],output,process

def main():
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--s24',type=Path)
    args=p.parse_args();binary=args.binary.resolve()
    with tempfile.TemporaryDirectory(prefix='staci-quality-json-') as tmp:
        work=Path(tmp);network=work/'network.inp'
        network.write_text(args.s24.read_text() if args.s24 else BASE)
        digest=hashlib.sha256(network.read_bytes()).digest()
        base={'schema_version':3,'inp_name':'network.inp'}
        if args.s24:
            for kind in ('tracer','water_age','chlorine'):
                for mode in ('steady','eps'):
                    cfg=dict(base,case_type=kind,mode=mode)
                    if kind=='tracer':cfg['source_node']='506480'
                    if kind=='chlorine':cfg.update(bulk_decay_per_day=-0.5,wall_decay_m_per_day=-0.001,
                        sources=[{'node_id':'506480','type':'CONCEN','strength':1}])
                    if mode=='eps':cfg.update(tmax_s=600,dt_s=60)
                    meta,frames,_,res=run(binary,work,cfg,kind+'-'+mode)
                    for frame in frames:
                        assert len(frame['nodes'])==714 and len(frame['links'])==731
                        assert frame['links']['470690']['transport_flow_m3s']==0
                    if mode=='eps':assert [f['time_s'] for f in frames]==list(range(0,601,60))
                    if kind=='water_age':
                        value=frames[-1]['nodes']['470690B']['value']
                        assert (abs(value-600)<1e-7 if mode=='eps' else value is None), (kind,mode,value)
            assert hashlib.sha256(network.read_bytes()).digest()==digest
            return
        for kind in ('tracer','water_age','chlorine'):
            results=[]
            for mode in ('steady','eps'):
                cfg=dict(base,case_type=kind,mode=mode)
                if kind=='tracer':cfg['source_node']='R1'
                if kind=='chlorine':cfg.update(bulk_decay_per_day=-864,wall_decay_m_per_day=0,
                    initial_concentration_mg_l=0,
                    sources=[{'node_id':'R1','type':'CONCEN','strength':1},
                             {'node_id':'R2','type':'CONCEN','strength':1}])
                if mode=='eps':cfg.update(tmax_s=1000,dt_s=1)
                result=run(binary,work,cfg,kind+'-'+mode);results.append(result)
                meta,frames,_,_=result
                value=frames[-1]['nodes']['J']['value']
                tau=math.pi*0.1**2/4*10/0.001
                expected=50 if kind=='tracer' else tau if kind=='water_age' else 0.001*math.exp(-0.01*tau)
                assert abs(value-expected)<(1e-5 if mode=='steady' else 1 if kind=='water_age' else 1e-5),(kind,mode,value,expected)
                assert meta['unit']==('%' if kind=='tracer' else 's' if kind=='water_age' else 'kg/m3')
            assert results[1][1][-1]['time_s']==1000
        # First-order wall decay: zero diffusivity disables film resistance.
        network.write_text(BASE.replace('UNITS LPS','UNITS LPS\nDIFFUSIVITY 0'))
        cfg=dict(base,case_type='chlorine',bulk_decay_per_day=0,wall_decay_m_per_day=-0.0864,
            sources=[{'node_id':'R1','type':'CONCEN','strength':1},{'node_id':'R2','type':'CONCEN','strength':1}])
        for mode in ('steady','eps'):
            use=dict(cfg,mode=mode)
            if mode=='eps':use.update(tmax_s=1000,dt_s=1)
            _,frames,_,_=run(binary,work,use,'wall-'+mode)
            expected=0.001*math.exp(-(4*1e-6/0.1)*(math.pi*0.1**2/4*10/0.001))
            assert abs(frames[-1]['nodes']['J']['value']-expected)<1e-7
        us=BASE.replace('UNITS LPS','UNITS GPM\nDIFFUSIVITY 0').replace('J 0 2','J 0 '+str(2/0.0630901964)).replace('R1 50','R1 '+str(50/0.3048)).replace('R2 50','R2 '+str(50/0.3048)).replace(' 10 100 120 0',' '+str(10/0.3048)+' '+str(100/25.4)+' 120 0')
        network.write_text(us)
        _,frames,_,_=run(binary,work,dict(cfg,mode='steady'),'wall-us')
        assert abs(frames[0]['nodes']['J']['value']-expected)<1e-7
        # Nonzero film transfer uses the same law in steady and EPS.
        network.write_text(BASE)
        outputs=[]
        for mode in ('steady','eps'):
            use=dict(cfg,mode=mode,wall_decay_m_per_day=-1)
            if mode=='eps':use.update(tmax_s=1000,dt_s=1)
            outputs.append(run(binary,work,use,'film-'+mode)[1][-1]['nodes']['J']['value'])
        assert abs(outputs[0]-outputs[1])<1e-6,outputs
        # Positive coefficients mean growth; mixed signs combine algebraically.
        flowing=BASE.replace('I 0 0\n','').replace('PC J I 10 100 120 0 CLOSED\n','').replace('I 0.25\n','')
        network.write_text(flowing.replace('UNITS LPS','UNITS LPS\nDIFFUSIVITY 0'))
        tau=math.pi*0.1**2/4*10/0.001
        for label,bulk,wall in [('bulk-growth',86.4,0),('wall-growth',0,0.0864),('mixed-sign',-8.64,0.0864),('zero',0,0)]:
            for mode in ('steady','eps'):
                case=dict(base,case_type='chlorine',mode=mode,bulk_decay_per_day=bulk,wall_decay_m_per_day=wall,
                    initial_concentration_mg_l=0,sources=[{'node_id':'R1','type':'CONCEN','strength':1},{'node_id':'R2','type':'CONCEN','strength':1}])
                if mode=='eps':case.update(tmax_s=1000,dt_s=1)
                _,frames,_,_=run(binary,work,case,label+'-'+mode)
                expected=0.001*math.exp((bulk/86400+4*wall/86400/0.1)*tau)
                assert abs(frames[-1]['nodes']['J']['value']-expected)<1e-6,(label,mode,frames[-1]['nodes']['J'],expected)
        # A control scheduled after the INP horizon must NOT be executed.
        text=section(BASE,'TIMES','DURATION 0:01\nHYDRAULIC TIMESTEP 0:00:30\nQUALITY TIMESTEP 0:00:01\nREPORT TIMESTEP 0:00:30')
        text=section(text,'CONTROLS','LINK P1 CLOSED AT TIME 0:01:30')
        network.write_text(text)
        cfg=dict(base,case_type='tracer',mode='eps',source_node='R1',tmax_s=245,dt_s=30)
        _,frames,out,_=run(binary,work,cfg,'held')
        assert frames[-1]['time_s']==245
        for f in frames:
            assert f['links']['P1']['transport_flow_m3s']>0
            assert f['nodes']['R1']['value']==100
        for source in ('J','I'):
            run(binary,work,dict(cfg,source_node=source),'origin-'+source)
        short=run(binary,work,dict(cfg,tmax_s=45),'short')[1]
        assert [f['time_s'] for f in short]==[0,30,45]
        # Tank boundary in held state: stop, preserve partial outputs, never clamp/continue.
        network.write_text("""[RESERVOIRS]
R 50
[TANKS]
T 0 10 0 11 2 0
[PIPES]
P R T 100 100 120 0 OPEN
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[TIMES]
DURATION 0
HYDRAULIC TIMESTEP 0:01
[END]
""")
        _,steady,_,_=run(binary,work,dict(base,case_type='tracer',mode='steady',source_node='R'),'tank-trace-steady')
        assert abs(steady[0]['nodes']['T']['value']-100)<1e-8
        _,steady,_,_=run(binary,work,dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day=-86.4,
            wall_decay_m_per_day=0,sources=[{'node_id':'R','type':'CONCEN','strength':1}]),'tank-chlorine-steady')
        flow=steady[0]['links']['P']['transport_flow_m3s']
        pipe_volume=math.pi*0.1**2/4*100
        volume=math.pi*10
        expected=0.001*math.exp(-0.001*pipe_volume/flow)/(1+0.001*volume/flow)
        assert abs(steady[0]['nodes']['T']['value']-expected)<1e-8
        _,steady,_,_=run(binary,work,dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day=8.64,
            wall_decay_m_per_day=0,sources=[{'node_id':'R','type':'CONCEN','strength':1}]),'tank-chlorine-growth')
        expected=0.001*math.exp(0.0001*pipe_volume/flow)/(1-0.0001*volume/flow)
        assert abs(steady[0]['nodes']['T']['value']-expected)<1e-8
        unstable=run(binary,work,dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day=86400,
            wall_decay_m_per_day=0,sources=[{'node_id':'R','type':'CONCEN','strength':1}]),'tank-unstable-growth',1)
        assert 'No stable steady chemical balance' in unstable.stderr
        _,frames,out,res=run(binary,work,dict(cfg,source_node='T',tmax_s=3600),'tank-limit',3)
        assert frames[0]['nodes']['T']['value']==100
        assert 0<frames[-1]['time_s']<3600
        assert 'QUALITY.TANK_LIMIT_HOLD' in res.stderr
        metadata=json.loads((out/'result.meta.json').read_text())
        assert metadata['simulation']['status']=='partial'
        network.write_text(BASE)
        unstable=run(binary,work,dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day=0.5,
            wall_decay_m_per_day=0),'stagnant-growth',1)
        assert 'QUALITY.STEADY_GROWTH' in unstable.stderr
        # Schema-3 initialization overrides ignored legacy QUALITY entries.
        network.write_text(BASE.replace('I 0.25','I -1'))
        run(binary,work,dict(base,case_type='water_age',mode='eps',tmax_s=10,dt_s=5),'age-default-initial')
        run(binary,work,dict(base,case_type='chlorine',mode='steady',initial_concentration_mg_l=0,
            bulk_decay_per_day=-0.5,wall_decay_m_per_day=0,sources=[]),'chlorine-override-initial')
        # Validation and original-input protection.
        network.write_text(BASE)
        invalid=[dict(base,case_type='tracer',mode='steady',source_node='missing'),
            dict(base,case_type='water_age',mode='steady',source_node='R1'),
            dict(base,case_type='water_age',mode='eps',tmax_s=10,dt_s=0),
            dict(base,case_type='water_age',mode='eps',tmax_s=10,dt_s=0.5),
            dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day='invalid',wall_decay_m_per_day=0),
            dict(base,case_type='chlorine',mode='steady',bulk_decay_per_day=-1,wall_decay_m_per_day=0,sources=[{'node_id':'R1','type':'SETPOINT','strength':1}])]
        for n,bad in enumerate(invalid):run(binary,work,bad,'invalid-'+str(n),2)
        duplicate=work/'duplicate.json';duplicate.write_text('{"schema_version":3,"schema_version":3}')
        process=subprocess.run([str(binary),'--quality',str(duplicate)],capture_output=True,text=True)
        assert process.returncode==2 and 'Duplicate JSON key' in process.stderr
        legacy=work/'legacy.json';legacy.write_text('{"schema_version":2}')
        process=subprocess.run([str(binary),'--quality',str(legacy)],capture_output=True,text=True)
        assert process.returncode==2 and 'PSToolboxReactRunner' in process.stderr
        assert hashlib.sha256(network.read_bytes()).digest()==digest
if __name__=='__main__':main()
