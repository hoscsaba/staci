"""General quality: static validation, coupled reactions, LTS and dispersion budgets."""
import argparse
import copy
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--validator',type=Path,required=True);p.add_argument('--source',type=Path,required=True)
    a=p.parse_args();binary=a.binary.resolve();validator=a.validator.resolve();source=a.source.resolve()
    with tempfile.TemporaryDirectory(prefix='staci-general-test-') as tmp:
        root=Path(tmp);count=0
        def inp(text):
            path=root/f'network-{len(list(root.glob("*.inp")))}.inp';path.write_text(text+'\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\nQUALITY NONE\n[TIMES]\nDURATION 24:00\nHYDRAULIC TIMESTEP 1:00\nREPORT TIMESTEP 1:00\n[END]\n');return path
        closed=inp('[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 10 28 120 0 CLOSED')
        def base(network=closed,n=1):
            return dict(schema_version=4,inp_name=str(network),output_folder='',case_type='multispecies',mode='steady',tmax_s=3600,dt_s=3600,transport=dict(advection=True,dispersion=False),solver=dict(spatial_adaptation=False,max_step_s=1000,cfl=.8,cells_per_pipe=4,relative_tolerance=1e-7,absolute_tolerance=1e-11),model=dict(species=[dict(name=f'C{i}',unit='mg/m3',storage='water_volume',initial=1,advection=True,dispersion_m2_s=0) for i in range(n)],parameters={},rates={},reactions={f'C{i}':'0' for i in range(n)},exchanges=[]),boundary_conditions=[])
        def check(j,valid=True,run=True,reference_chains=False):
            nonlocal count
            count+=1;work=root/str(count);work.mkdir();j=copy.deepcopy(j);j['output_folder']=str(work/'result');control=work/'control.json';control.write_text(json.dumps(j))
            proc=subprocess.run([str(validator),str(control),'--json'],capture_output=True,text=True,timeout=60)
            result=json.loads(proc.stdout);assert result['valid']==valid,(result,proc.stderr)
            assert proc.returncode==(0 if valid else 2),(proc.returncode,proc.stderr)
            assert not (work/'result').exists(),'Validator must not create output or run hydraulics'
            if not valid or not run:return result
            env=os.environ.copy();env.pop('STACI_REFERENCE_CHAINS',None)
            if reference_chains:env['STACI_REFERENCE_CHAINS']='1'
            proc=subprocess.run([str(binary),'--quality',str(control)],cwd=work,env=env,capture_output=True,text=True,timeout=120)
            assert proc.returncode==0,(proc.stdout,proc.stderr)
            frames=[json.loads(line) for line in (work/'result/result-quality.jsonl').read_text().splitlines()]
            return frames[1:],json.loads((work/'result/run.json').read_text())
        # Dynamic species count and independent exact affine kinetics.
        for n in (1,3,7):
            j=base(n=n);j['model']['parameters']={'k':dict(value=-1,unit='1/day')};j['model']['reactions']={f'C{i}':'k*C'+str(i) for i in range(n)}
            frames,_=check(j);expected=math.exp(-3600/86400)
            assert max(abs(v-expected) for v in frames[-1]['links']['P']['mean'].values())<2e-7
        # All existing quantities are one-species models through this engine.
        for kind,name,rhs,expected in [('tracer','C0','0',1),('water_age','C0','1',3601),('chlorine','C0','-C0/86400',math.exp(-3600/86400))]:
            j=base();j['case_type']=kind;j['model']['reactions'][name]=rhs
            if kind=='water_age': j['model']['species'][0]['unit']='s'
            if kind=='chlorine': j['model']['parameters']={'kb':dict(value=-1,unit='1/day')};j['model']['reactions'][name]='kb*C0'
            f,_=check(j);assert abs(f[-1]['links']['P']['mean'][name]-expected)<2e-7
        thesis=json.loads((source/'examples/quality/multispecies/thesis-2-6.json').read_text());thesis.update(inp_name=str(closed),mode='steady',tmax_s=3600,dt_s=3600);thesis['transport']['advection']=False;thesis['boundary_conditions']=[];thesis['solver']['relative_tolerance']=1e-8
        f,_=check(thesis);actual=f[-1]['links']['P']['mean']
        # Independent RK4 reference, equations (2)-(6), units seconds.
        def derivative(y,growth=True):
            sb,sf,xb,xf=y;mb=.8/86400*sb/(25+sb) if growth else 0;mf=.5/86400*sf/(25+sf) if growth else 0;flux=.1/86400*(sb-sf)
            return [-mb*xb/.4-4/.028*flux,flux/.001-mf*xf/.4,(mb-.05/86400)*xb if growth else 0,(mf-.03/86400)*xf if growth else 0]
        y=[100,25,1,100]
        for step in range(3600):
            k1=derivative(y);k2=derivative([v+k/2 for v,k in zip(y,k1)]);k3=derivative([v+k/2 for v,k in zip(y,k2)]);k4=derivative([v+k for v,k in zip(y,k3)])
            y=[v+(a+2*b+2*c+d)/6 for v,a,b,c,d in zip(y,k1,k2,k3,k4)]
        for name,value in zip(('Sb','Sf','Xb','Xf'),y):assert abs(actual[name]-value)<2e-4,(name,actual[name],value)
        # Interfacial transfer conserves substrate for either flux direction.
        for sb,sf in ((100,25),(25,100)):
            j=copy.deepcopy(thesis)
            for k in ('mumax_b','mumax_f','kd_b','kd_f'):j['model']['parameters'][k]['value']=0
            j['model']['species'][0]['initial']=sb;j['model']['species'][1]['initial']=sf
            f,_=check(j);v=f[-1]['links']['P']['mean'];ratio=4/.028*.001
            assert abs(v['Sb']+ratio*v['Sf']-sb-ratio*sf)<1e-8
        # Unequal pipe clocks and uniform concentration preservation.
        series=inp('[JUNCTIONS]\nJ1 0 0\nJ2 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nSHORT R J1 10 100 120 0 OPEN\nLONG J1 J2 100 100 120 0 OPEN')
        j=base(series);j.update(tmax_s=500,dt_s=500);j['solver']['max_step_s']=10000;j['boundary_conditions']=[dict(node_id='R',species='C0',value=1)]
        f,r=check(j);assert r['transport_contraction']['chains']==1
        assert r['pipe_steps']['SHORT']==r['pipe_steps']['LONG']
        # The uncontracted reference still tests genuinely independent clocks.
        f,r=check(j,reference_chains=True);assert r['pipe_steps']['SHORT']>5*r['pipe_steps']['LONG'],r
        for v in f[-1]['links'].values():assert abs(v['mean']['C0']-1)<1e-6,v
        # Pure network dispersion across different pipe clocks. Reflecting outer
        # nodes: the only reservoir connection is closed. No hydraulic advection.
        diffusion=inp('[JUNCTIONS]\nJ1 0 0\nJ2 0 0\nJ3 0 0\n[RESERVOIRS]\nR 50\n[PIPES]\nCLOSED R J1 1 100 120 0 CLOSED\nP1 J1 J2 10 100 120 0 OPEN\nP2 J2 J3 20 100 120 0 OPEN')
        j=base(diffusion);j.update(tmax_s=100,dt_s=100);j['transport']=dict(advection=False,dispersion=True);j['model']['species'][0]['dispersion_m2_s']=.1;j['pipe_overrides']={'P2':{'initial':{'C0':0}}}
        f,r=check(j);v=f[-1]['links'];assert abs(10*v['P1']['mean']['C0']+20*v['P2']['mean']['C0']-10)<1e-9,v
        assert 0<v['P2']['mean']['C0']<v['P1']['mean']['C0']<1
        assert r['pipe_steps']['P1']>r['pipe_steps']['P2']
        # Advective transport with zero-volume valve and time-dependent source.
        valve=inp('[JUNCTIONS]\nJ1 0 0\nJ2 0 0\nJ3 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP1 R J1 10 100 120 0 OPEN\nP2 J2 J3 10 100 120 0 OPEN\n[VALVES]\nV J1 J2 100 TCV 0 0')
        j=base(valve);j.update(tmax_s=1000,dt_s=500);j['boundary_conditions']=[dict(node_id='R',species='C0',value=1,history=[[100,2]])]
        f,_=check(j);assert abs(f[-1]['nodes']['J3']['C0']-2)<1e-5
        # Dynamic mixed tank, isolated reaction: no forcing, exact first order.
        tank=inp('[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR 50\n[TANKS]\nT 0 10 0 20 10 0\n[PIPES]\nP R J 10 100 120 0 CLOSED\nPT T J 10 100 120 0 CLOSED')
        j=base(tank);j['mode']='eps';j['model']['parameters']={'kb':dict(value=-1,unit='1/day')};j['model']['reactions']['C0']='kb*C0'
        f,_=check(j);assert abs(f[-1]['nodes']['T']['C0']-math.exp(-3600/86400))<2e-7
        # Advective front convergence against the cell-averaged exact solution.
        front=inp('[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R J 100 100 120 0 OPEN')
        errors=[]
        for cells in (8,32):
            j=base(front);j.update(tmax_s=400,dt_s=400);j['solver']['cells_per_pipe']=cells;j['model']['species'][0]['initial']=0
            j['boundary_conditions']=[dict(node_id='R',species='C0',value=1)]
            f,_=check(j);p=f[-1]['links']['P'];position=p['flow_m3s']/(math.pi*.1**2/4)*400;dx=100/cells
            expected=[min(1,max(0,(position-k*dx)/dx)) for k in range(cells)]
            errors.append(sum(abs(row[0]-v) for row,v in zip(p['cells'],expected))/cells)
        assert errors[1]<.8*errors[0],errors
        # Stagnant node water ages too, and an explicitly marked tank stays 100%.
        j=base();j['model']['species'][0]['unit']='s';j['model']['reactions']['C0']='1'
        f,_=check(j);assert abs(f[-1]['nodes']['J']['C0']-3601)<1e-8
        j=base(tank);j['model']['species'][0]['unit']='%';j['boundary_conditions']=[dict(node_id='T',species='C0',value=100)]
        f,_=check(j);assert f[-1]['nodes']['T']['C0']==100
        # EPS reversal retains film in fixed spatial cells.
        reverse=inp('[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR1 50 H\nR2 45\n[PIPES]\nP1 R1 J 100 100 120 0 OPEN\nP2 J R2 100 100 120 0 OPEN\n[PATTERNS]\nH 1 0.8 1.2\n[TIMES]\nPATTERN TIMESTEP 0:10')
        j=base(reverse);j.update(mode='eps',tmax_s=1800,dt_s=600);j['model']['species'].append(dict(name='film',unit='mg/m3',storage='biofilm_volume',initial=7,advection=False,dispersion_m2_s=0));j['model']['reactions']['film']='0'
        j['boundary_conditions']=[dict(node_id='R1',species='C0',value=1),dict(node_id='R2',species='C0',value=2)]
        f,_=check(j);assert f[0]['links']['P1']['flow_m3s']>0 and f[2]['links']['P1']['flow_m3s']<0
        for frame in f:
            for link in frame['links'].values():assert link['mean']['film']==7 and 1-1e-8<=link['mean']['C0']<=2+1e-8
        # Filling mixed tank: passive amount equals imported water volume.
        filling=inp('[RESERVOIRS]\nR 50\n[TANKS]\nT 0 10 0 20 10 0\n[PIPES]\nP R T 10000 50 120 0 OPEN')
        j=base(filling);j.update(mode='eps',tmax_s=600,dt_s=600);j['node_initial_conditions']={'T':{'C0':0}};j['boundary_conditions']=[dict(node_id='R',species='C0',value=1)]
        f,_=check(j);v0=f[0]['nodes']['T']['volume_m3'];v1=f[-1]['nodes']['T']['volume_m3'];assert v1>v0
        assert abs(f[-1]['nodes']['T']['C0']-(1-v0/v1))<1e-7
        # Disabling advection does not erase the hydraulic context for reactions.
        j=base(front);j.update(tmax_s=10,dt_s=10);j['transport']['advection']=False
        j['model']['parameters']={'alpha':dict(value=.01,unit='1')};j['model']['reactions']['C0']='-alpha*abs(velocity)/length*C0'
        f,_=check(j);link=f[-1]['links']['P'];assert link['flow_m3s']>0 and link['transport_flow_m3s']==0
        expected=math.exp(-.01*link['flow_m3s']/(math.pi*.1**2/4)/100*10)
        assert abs(link['mean']['C0']-expected)<1e-8
        # Optimized local node groups against the global coupling reference.
        for network in (series,valve,filling):
            j=base(network);j.update(tmax_s=300,dt_s=150);j['solver']['max_step_s']=17
            local,_=check(j);j['solver']['node_coupling']='global_reference';reference,_=check(j)
            for left,right in zip(local,reference):
                for name,values in left['nodes'].items():
                    for key,value in values.items():assert abs(value-right['nodes'][name][key])<1e-8,(name,key,value,right['nodes'][name][key])
                for name,values in left['links'].items():
                    assert abs(values['mean']['C0']-right['links'][name]['mean']['C0'])<1e-8
        # Scalar allocation-free transport versus the vector implementation.
        j=base(series);j.update(tmax_s=300,dt_s=150);j['boundary_conditions']=[dict(node_id='R',species='C0',value=2)]
        scalar,_=check(j);j['model']['species'].append(dict(name='dummy',unit='1',storage='water_volume',initial=2,advection=True,dispersion_m2_s=0));j['model']['reactions']['dummy']='0'
        vector,_=check(j)
        for a,b in zip(scalar,vector):
            for name in a['links']:assert abs(a['links'][name]['mean']['C0']-b['links'][name]['mean']['C0'])<1e-8
        # Unequal pipe clocks must not make water older than elapsed time.
        j=base(series);j.update(tmax_s=600,dt_s=150);j['model']['species'][0].update(unit='s',initial=0);j['model']['reactions']['C0']='1';j['solver']['max_step_s']=60
        f,_=check(j)
        for frame in f:
            vals=[v['C0'] for v in frame['nodes'].values()]+[v['mean']['C0'] for v in frame['links'].values()]
            assert min(vals)>=-1e-8 and max(vals)<=frame['time_s']+1e-8,(frame['time_s'],min(vals),max(vals))
        # Rule lookahead must not zero flows in the still-open interval.
        closing=inp('[JUNCTIONS]\nJ 0 0\n[RESERVOIRS]\nR 50\n[TANKS]\nT 0 10 0 20 10 0\n[PIPES]\nA R J 1000 100 120 0 OPEN\nB J T 1000 100 120 0 OPEN\n[RULES]\nRULE CLOSE\nIF SYSTEM TIME >= 0:10\nTHEN LINK A STATUS IS CLOSED\nPRIORITY 1')
        j=base(closing);j.update(mode='eps',tmax_s=1200,dt_s=600);j['node_initial_conditions']={'T':{'C0':0}};j['boundary_conditions']=[dict(node_id='R',species='C0',value=1)]
        f,_=check(j);assert f[0]['links']['A']['transport_flow_m3s']>0
        assert f[1]['nodes']['T']['volume_m3']>f[0]['nodes']['T']['volume_m3']
        assert f[1]['nodes']['T']['C0']>0
        assert abs(f[-1]['nodes']['T']['C0']-f[1]['nodes']['T']['C0'])<1e-8
        # Invalid controls cannot reach hydraulics or create result directories.
        bad=[]
        j=base();j['model']['reactions']={};bad.append(j)
        j=base();j['model']['reactions']['C0']='missing*C0';bad.append(j)
        j=base();j['model']['rates']={'a':'b','b':'a'};bad.append(j)
        j=base();j['solver']['cfl']=1;bad.append(j)
        j=base();j['model']['species'][0]['storage']='biofilm_volume';bad.append(j)
        j=base();j['model']['reactions']['C0']='C0/0';bad.append(j)
        j=base();j['model']['parameters']={'k':{'value':1}};bad.append(j)
        j=base();j['boundary_conditions']=[dict(node_id='missing',species='C0',value=1)];bad.append(j)
        j=base();j['model']['species'].append(copy.deepcopy(j['model']['species'][0]));bad.append(j)
        j=base();j['solver']['unused']=1;bad.append(j)
        j=base();j['model']['parameters']={'wrong':dict(value=1,unit='m')};j['model']['reactions']['C0']='wrong*C0';bad.append(j)
        j=base();j['model']['species'][0]['unit']='mg/L';j['model']['parameters']={'K':dict(value=1,unit='mg/m3')};bad.append(j)
        for j in bad:check(j,False)
        duplicate=root/'duplicate.json';duplicate.write_text('{"schema_version":4,"schema_version":4}')
        proc=subprocess.run([str(validator),str(duplicate)],capture_output=True,text=True);assert proc.returncode==2 and 'Duplicate JSON key' in proc.stdout
        print(f'PASS: {count} controls, multispecies reactions, thesis reference, transfer/dispersion conservation, unequal pipe steps, valve, tank and validator rejection cases')

if __name__=='__main__':main()
