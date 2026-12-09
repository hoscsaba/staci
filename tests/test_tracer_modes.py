#!/usr/bin/env python3
"""Tracer CLI integration: analytic mixing, steady/EPS agreement and S24 isolation."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

BASE = """[JUNCTIONS]
J 0 2
I 0 0
[RESERVOIRS]
R1 50
R2 50
[PIPES]
P1 R1 J 10 100 120 0 OPEN
P2 R2 J 10 100 120 0 OPEN
PC J I 10 100 120 0 CLOSED
[OPTIONS]
UNITS LPS
HEADLOSS H-W
QUALITY CHEMICAL Chlorine mg/L
[QUALITY]
I 0.25
[SOURCES]
R1 CONCEN 1
R2 CONCEN 3
[REACTIONS]
GLOBAL BULK -20
GLOBAL WALL -1
[TIMES]
DURATION 2:00
HYDRAULIC TIMESTEP 0:05
QUALITY TIMESTEP 0:01
REPORT TIMESTEP 0:05
[END]
"""
def run(binary, folder, model, mode, override='tracer', expected=0):
    prefix=folder/f'{model.stem}-{mode}-{override or "inp"}'
    args=[str(binary), '-q' if mode=='steady' else '-z',str(model),'-o',str(prefix)]
    if override: args+=['--quality-mode',override]
    result=subprocess.run(args,cwd=folder,capture_output=True,text=True,timeout=180)
    assert result.returncode==expected,(args,result.returncode,result.stdout[-1500:],result.stderr[-2000:])
    if expected: return result
    lines=[json.loads(line) for line in Path(str(prefix)+'-quality.jsonl').read_text().splitlines()]
    return lines[0],lines[1:],result

def near(actual, expected):
    assert actual is not None and abs(actual-expected)<1e-8,(actual,expected)

def section(text,name,body):
    pattern=rf'(?ims)^\[{name}\]\s*\n.*?(?=^\[|\Z)'
    if re.search(pattern,text): return re.sub(pattern,f'[{name}]\n{body}\n\n',text)
    return text.replace('[END]',f'[{name}]\n{body}\n[END]')

def main():
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--s24',type=Path)
    a=p.parse_args();binary=a.binary.resolve()
    with tempfile.TemporaryDirectory(prefix='staci-tracer-') as tmp:
        folder=Path(tmp)
        if a.s24:
            text=a.s24.read_text()
            text=section(text,'TIMES','DURATION 0:10\nHYDRAULIC TIMESTEP 0:05\nQUALITY TIMESTEP 0:01\nREPORT TIMESTEP 0:05')
            text=section(text,'SOURCES','506480 CONCEN 1')
            text=section(text,'QUALITY','470690B 0.25')
            model=folder/'s24.inp';model.write_text(text)
            for mode in ('steady','eps'):
                meta,frames,res=run(binary,folder,model,mode)
                assert meta['model']=='tracer'
                if mode=='eps': assert [f['time_s'] for f in frames]==[0,300,600]
                for frame in frames:
                    assert len(frame['nodes'])==714 and len(frame['links'])==731
                    near(frame['nodes']['470690B']['value'],0.00025)
                    near(frame['links']['470690']['transport_flow_m3s'],0)
                    assert frame['links']['470690']['status']=='no_exchange'
                    assert all(v['value'] is not None for v in frame['nodes'].values())
                assert 'HYDRAULICS.ISOLATED_COMPONENT' in res.stderr
                if mode=='steady':
                    assert frames[-1]['nodes']['470690B']['status']=='initial_value_retained'
                    assert 'QUALITY.STAGNANT' in res.stderr
            return
        model=folder/'mix.inp';model.write_text(BASE)
        steady=run(binary,folder,model,'steady');eps=run(binary,folder,model,'eps')
        near(steady[1][-1]['nodes']['J']['value'],0.002)
        near(eps[1][-1]['nodes']['J']['value'],0.002)
        for data in (steady,eps):
            near(data[1][-1]['nodes']['I']['value'],0.00025)
            assert data[0]['unit']=='kg/m3'
        # TRACE ignores chemical sources/reactions and starts at zero outside the origin.
        trace=folder/'trace.inp';trace.write_text(BASE.replace('QUALITY CHEMICAL Chlorine mg/L','QUALITY TRACE R1'))
        for mode in ('steady','eps'):
            meta,frames,res=run(binary,folder,trace,mode,override='')
            assert meta['unit']=='1' and meta['model']=='trace'
            if mode=='eps':
                for link in frames[0]['links'].values(): near(link['value'],0)
            near(frames[-1]['nodes']['J']['value'],0.5)
            near(frames[-1]['nodes']['R1']['value'],1)
            near(frames[-1]['nodes']['R2']['value'],0)
        # Tracing an internal node marks all water leaving that node.
        trace.write_text(trace.read_text().replace('TRACE R1','TRACE J'))
        for mode in ('steady','eps'):
            _,frames,_=run(binary,folder,trace,mode,override='')
            near(frames[-1]['nodes']['J']['value'],1)
        invalid=folder/'invalid.inp';invalid.write_text(BASE.replace('R1 CONCEN 1','DOES_NOT_EXIST CONCEN 1'))
        for mode in ('steady','eps'): run(binary,folder,invalid,mode,expected=2)
        invalid.write_text(BASE.replace('QUALITY CHEMICAL Chlorine mg/L','QUALITY TRACE DOES_NOT_EXIST'))
        for mode in ('steady','eps'): run(binary,folder,invalid,mode,override='',expected=2)
        # Valve/pipe control changes the supplied mixture during EPS.
        controlled=folder/'controlled.inp';controlled.write_text(section(BASE,'CONTROLS','LINK P1 CLOSED AT TIME 1:00'))
        _,frames,_=run(binary,folder,controlled,'eps')
        near(next(f for f in frames if f['time_s']==1800)['nodes']['J']['value'],0.002)
        near(next(f for f in frames if f['time_s']==5400)['nodes']['J']['value'],0.003)
        # A pulse clears again; steady takes the time-zero forcing.
        pulse=folder/'pulse.inp';pulse.write_text(section(BASE.replace('R1 CONCEN 1','R1 CONCEN 1 P').replace('R2 CONCEN 3','R2 CONCEN 0'),'PATTERNS','P 1 0').replace('HYDRAULIC TIMESTEP','PATTERN TIMESTEP 1:00\nHYDRAULIC TIMESTEP'))
        _,frames,_=run(binary,folder,pulse,'eps')
        near(next(f for f in frames if f['time_s']==1800)['nodes']['J']['value'],0.0005)
        near(next(f for f in frames if f['time_s']==5400)['nodes']['J']['value'],0)
        # A dynamically closed CV leaks numerically into parallel zero-demand
        # paths. None of that continuation flow may transport tracer.
        dynamic=folder/'dynamic-cv.inp'
        dynamic.write_text("""[JUNCTIONS]
A 100 10
B 100 0
C 100 0
D 100 0
X 100 0
[RESERVOIRS]
R 150
S 155
[PIPES]
P R A 100 150 120 0 OPEN
AB A B 10 600 120 0 OPEN
AC A C 10 600 120 0 OPEN
BD B D 10 600 120 0 OPEN
CD C D 10 600 120 0 OPEN
CV D X 1 600 120 0 CV
[VALVES]
V X S 600 TCV 0 0
[STATUS]
V CLOSED
[OPTIONS]
UNITS LPS
HEADLOSS H-W
QUALITY TRACE R
[END]
""")
        _,frames,_=run(binary,folder,dynamic,'steady',override='')
        for name in ('AB','AC','BD','CD','CV','V'):
            link=frames[-1]['links'][name]
            assert link['status']=='no_exchange', (name,link)
            near(link['transport_flow_m3s'],0)
        near(frames[-1]['nodes']['A']['value'],1)
if __name__=='__main__': main()
