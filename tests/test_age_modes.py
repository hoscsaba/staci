#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
import tempfile
from test_tracer_modes import BASE, run, near, section

def main():
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--s24',type=Path)
    a=p.parse_args();binary=a.binary.resolve()
    with tempfile.TemporaryDirectory(prefix='staci-age-') as tmp:
        folder=Path(tmp)
        if a.s24:
            text=section(a.s24.read_text(),'TIMES','DURATION 0:10\nHYDRAULIC TIMESTEP 0:05\nQUALITY TIMESTEP 0:01\nREPORT TIMESTEP 0:05')
            text=section(text,'QUALITY','470690B 0.25')
            model=folder/'s24.inp';model.write_text(text)
            for mode in ('steady','eps'):
                meta,frames,res=run(binary,folder,model,mode,'age')
                assert meta['model']=='age' and meta['unit']=='s'
                for frame in frames:
                    assert len(frame['nodes'])==714 and len(frame['links'])==731
                    near(frame['links']['470690']['transport_flow_m3s'],0)
                    node=frame['nodes']['470690B']
                    if mode=='steady':
                        assert node['value'] is None and node['status']=='unbounded_age'
                        assert frame['links']['470690']['value'] is None
                    else: near(node['value'],900+frame['time_s'])
                if mode=='steady':
                    assert 'QUALITY.AGE_UNBOUNDED' in res.stderr
                    assert frames[-1]['nodes']['123702']['value']>0
                else: assert [f['time_s'] for f in frames]==[0,300,600]
            return
        model=folder/'age.inp';model.write_text(BASE)
        steady=run(binary,folder,model,'steady','age');eps=run(binary,folder,model,'eps','age')
        assert steady[0]['quantity']=='water_age' and steady[0]['unit']=='s'
        assert steady[1][0]['nodes']['I']=={'value':None,'status':'unbounded_age'}
        assert 'QUALITY.AGE_UNBOUNDED' in steady[2].stderr
        # 10 m of 100 mm pipe at 1 L/s = 78.5398 s per branch.
        expected=3.141592653589793*0.1**2/4*10/0.001
        assert abs(steady[1][0]['nodes']['J']['value']-expected)<1e-5
        assert abs(eps[1][-1]['nodes']['J']['value']-expected)<1.0
        for frame in eps[1]:
            near(frame['nodes']['I']['value'],900+frame['time_s'])
            near(frame['links']['PC']['value'],900+frame['time_s'])
            near(frame['nodes']['R1']['value'],0)
        # INP-selected AGE behaves the same as the CLI override.
        model.write_text(BASE.replace('QUALITY CHEMICAL Chlorine mg/L','QUALITY AGE'))
        _,frames,_=run(binary,folder,model,'steady','')
        assert abs(frames[0]['nodes']['J']['value']-expected)<1e-5
        invalid=folder/'invalid.inp';invalid.write_text(BASE.replace('I 0.25','I -1'))
        for mode in ('steady','eps'):run(binary,folder,invalid,mode,'age',2)
        # Pure AGE ignores chemical kinetics even when non-first-order.
        model.write_text(BASE.replace('GLOBAL BULK -20','ORDER BULK 2\nGLOBAL BULK -20'))
        run(binary,folder,model,'steady','age');run(binary,folder,model,'eps','age')
        # A storage-only isolated tank must age in EPS, not reset as a reservoir.
        tank_text=section(BASE,'TANKS','T 0 10 0 20 2 0')
        tank_text=tank_text.replace('PC J I 10 100 120 0 CLOSED','PC J I 10 100 120 0 CLOSED\nPT J T 10 100 120 0 CLOSED')
        tank_text=section(tank_text,'QUALITY','I 0.25\nT 1')
        model.write_text(tank_text)
        _,frames,res=run(binary,folder,model,'eps','age')
        for frame in frames:near(frame['nodes']['T']['value'],3600+frame['time_s'])
        _,frames,res=run(binary,folder,model,'steady','age')
        assert frames[0]['nodes']['T']['value'] is None
        assert 'QUALITY.AGE_TANK_SNAPSHOT' in res.stderr
        model.write_text(section(tank_text,'MIXING','T FIFO'))
        run(binary,folder,model,'eps','age',2)
if __name__=='__main__':main()
