"""Schema-4 EPS and direct equilibrium checked against native EPANET 2.2.

EPANET has no direct quality equilibrium solve. Its constant-hydraulic EPS must
reach a checked plateau before it can serve as the stationary reference.
Transient arrival fronts are included in time-integrated errors, not discarded.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import subprocess
import tempfile
from epanet_eps_reference import simulate

KINDS = ('tracer', 'water_age', 'chlorine')
# Species-unit tolerances, fixed before running: percent, seconds, mg/L.
EPS_MEAN = {'tracer': 1.0, 'water_age': 12., 'chlorine': .01}
STEADY = {'tracer': .001, 'water_age': 2., 'chlorine': .001}


def network(kind, scenario, duration, quality_step=1, wall=False):
    option = {'tracer': 'TRACE R1', 'water_age': 'AGE',
              'chlorine': 'CHEMICAL Chlorine mg/L'}[kind]
    if scenario == 'tank':
        topology = ('[JUNCTIONS]\nJ 0 1\n[TANKS]\nT 0 40 20 60 2 0\n'
                    '[RESERVOIRS]\nR1 45\n[PIPES]\n'
                    'P1 R1 T 100 100 120 0 OPEN\nP2 T J 100 100 120 0 OPEN\n')
        supplies = ['R1']
    elif scenario == 'pipe':
        topology='[JUNCTIONS]\nJ 0 1\n[RESERVOIRS]\nR1 50\n[PIPES]\nP R1 J 100 100 120 0 OPEN\n'
        supplies=['R1']
    else:
        pattern = ' D' if scenario == 'varying' else ''
        topology = ('[JUNCTIONS]\nM 0 0.2'+pattern+'\nJ 0 2'+pattern+'\n'
                    '[RESERVOIRS]\nR1 50\nR2 50\n[PIPES]\n'
                    'P1 R1 M 100 100 120 0 OPEN\n'
                    'P2 R2 M 150 100 120 0 OPEN\n'
                    'P3 M J 100 100 120 0 OPEN\n')
        if scenario == 'varying':
            topology += '[PATTERNS]\nD 1 1.5 0.5 1\n'
        if scenario == 'controlled':
            topology += '[CONTROLS]\nLINK P1 CLOSED AT TIME 1:00\nLINK P1 OPEN AT TIME 1:30\n'
        supplies = ['R1', 'R2']
    quality = ''
    if kind == 'chlorine':
        quality = '[QUALITY]\n' + ''.join(n+' 1\n' for n in supplies)
        if scenario=='pipe': quality += 'J 1\n'
        quality += '[REACTIONS]\nORDER BULK 1\nORDER WALL 1\nGLOBAL BULK -1\nGLOBAL WALL '+('-0.01' if wall else '0')+'\n'
    return (topology + quality + '[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n'
            'DIFFUSIVITY 0\nTOLERANCE 0.000000001\nQUALITY '+option+'\n'
            '[TIMES]\nDURATION '+str(duration//3600)+':00\n'
            'HYDRAULIC TIMESTEP 0:05\nPATTERN TIMESTEP 0:30\n'
            'QUALITY TIMESTEP 0:00:'+str(quality_step).zfill(2)+'\n'
            'REPORT TIMESTEP 0:01\n[END]\n')


def model(kinds, wall=False):
    species = [dict(name=k, unit={'tracer':'%', 'water_age':'s','chlorine':'mg/L'}[k],
                    storage='water_volume', initial=0, advection=True,
                    absolute_tolerance={'tracer':.05,'water_age':2.,'chlorine':.0002}[k])
               for k in kinds]
    parameters = {'kb':dict(value=-1,unit='1/day')} if 'chlorine' in kinds else {}
    if wall: parameters.update(kw=dict(value=-.01,unit='m/day'),D=dict(value=.1,unit='m'))
    reactions = {k: {'tracer':'0','water_age':'1',
                     'chlorine':'(kb+4*kw/D)*chlorine' if wall else 'kb*chlorine'}[k]
                 for k in kinds}
    return dict(species=species, parameters=parameters, rates={}, reactions=reactions,
                exchanges=[], tank_reactions={k:('kb*chlorine' if k=='chlorine' else reactions[k]) for k in kinds})


def control(inp, kinds, scenario, mode, horizon, wall=False):
    supplies = ['R1'] if scenario in ('tank','pipe') else ['R1','R2']
    return dict(schema_version=4, inp_name=str(inp), output_folder='',
                case_type=kinds[0] if len(kinds)==1 else 'multispecies', mode=mode,
                tmax_s=0 if mode=='equilibrium' else horizon, dt_s=60,
                transport=dict(advection=True,dispersion=False),model=model(kinds,wall),
                # Deliberately omit spatial_adaptation: test the release default.
                solver=dict(max_step_s=5, cells_per_pipe=1 if mode=="equilibrium" else 32,
                            spatial_min_cells=1 if mode=="equilibrium" else 16,
                            spatial_interval_s=10, spatial_max_cells=256),
                boundary_conditions=[dict(node_id=n,species=k,
                    value=(100 if n=='R1' else 0) if k=='tracer' else 0 if k=='water_age' else 1)
                    for n in supplies for k in kinds])


def native(library, work, kind, scenario, horizon, step=1, wall=False):
    work.mkdir(parents=True,exist_ok=True)
    inp=work/'network.inp';inp.write_text(network(kind,scenario,horizon,step,wall))
    ref=simulate(library,inp,work)
    assert ref['quality_status']=='available',ref['quality_status']
    assert not ref['warnings'],ref['warnings']
    return inp,ref


def values(ref,kind):
    # Native helper returns SI chemicals (kg/m3), age seconds, TRACE percent.
    factor=1000 if kind=='chlorine' else 1
    return {t:{n:v*factor for n,v in f['quality_nodes'].items()} for t,f in ref['frames'].items()}


def solve(binary,validator,work,cfg):
    work.mkdir(parents=True,exist_ok=True);cfg=copy.deepcopy(cfg);cfg['output_folder']=str(work/'out')
    path=work/'control.json';path.write_text(json.dumps(cfg))
    v=subprocess.run([str(validator),str(path),'--json'],capture_output=True,text=True,timeout=30)
    audit=json.loads(v.stdout);assert v.returncode==0 and audit['valid'],audit
    assert audit['spatial_adaptation'],audit
    p=subprocess.run([str(binary),'--quality',str(path),'--head-tolerance-m','1e-8','--mass-tolerance-kg-s','1e-10'],cwd=work,capture_output=True,text=True,timeout=120)
    assert p.returncode==0,(work.name,p.stdout[-1000:],p.stderr[-3000:])
    rec=json.loads((work/'out/run.json').read_text())
    frames=[json.loads(line) for line in (work/'out/result-quality.jsonl').read_text().splitlines()][1:]
    for f in frames:
        assert all(math.isfinite(x) and x>=-1e-8 for n in f['nodes'].values() for x in n.values()),(work.name,f)
    if cfg['mode']=='equilibrium':
        assert rec['physical_time_steps']==0 and rec['scaled_residual_inf']<=rec['residual_tolerance'],rec
        assert rec['spatial_checked'],rec
    return frames,rec


def solve_legacy(binary,work,inp,kind,scenario,mode,horizon,wall=False):
    work.mkdir(parents=True,exist_ok=True)
    cfg=dict(schema_version=3,inp_name=str(inp),output_folder=str(work/'out'),
             case_type=kind,mode='steady' if mode=='equilibrium' else 'eps')
    if mode!='equilibrium': cfg.update(tmax_s=horizon,dt_s=1)
    if kind=='tracer': cfg['source_node']='R1'
    if kind=='chlorine':
        cfg.update(initial_concentration_mg_l=0,bulk_decay_per_day=-1,
                   wall_decay_m_per_day=-.01 if wall else 0,
                   sources=[dict(node_id=n,type='CONCEN',strength=1)
                            for n in (['R1'] if scenario=='tank' else ['R1','R2'])])
    path=work/'control.json';path.write_text(json.dumps(cfg))
    p=subprocess.run([str(binary),'--quality',str(path),'--head-tolerance-m','1e-8','--mass-tolerance-kg-s','1e-10'],cwd=work,capture_output=True,text=True,timeout=120)
    assert p.returncode==0,(work.name,p.stdout[-1000:],p.stderr[-3000:])
    data=[json.loads(line) for line in (work/'out/result-quality.jsonl').read_text().splitlines()][1:]
    factor=1000 if kind=='chlorine' else 1
    return [dict(time_s=f['time_s'],nodes={n:{kind:v['value']*factor} for n,v in f['nodes'].items()}) for f in data if int(f['time_s'])%60==0]


def compare(frames,refs,mode,summary,name):
    for kind,ref in refs.items():
        nodes=list(next(iter(ref.values())))
        if mode=='equilibrium':
            times=sorted(ref);last=times[-1]
            # Require all nodes to have settled throughout the last hour.
            drift=max(abs(ref[t][n]-ref[last][n]) for t in times if t>=last-3600 for n in nodes)
            assert drift<STEADY[kind]*.01,(name,kind,'native not stationary',drift)
            error=max(abs(frames[0]['nodes'][n][kind]-ref[last][n]) for n in nodes)
            assert error<STEADY[kind],(name,kind,'stationary',error)
            summary.append(dict(case=name,species=kind,max_error=error,native_last_hour_drift=drift,limit=STEADY[kind]))
        else:
            assert [int(f['time_s']) for f in frames]==sorted(ref),'Missing report samples'
            errors=[]
            for n in nodes:
                # Trapezoidal time average includes the initial state and fronts.
                e=[abs(f['nodes'][n][kind]-ref[int(f['time_s'])][n]) for f in frames]
                errors.append((sum(e)-.5*(e[0]+e[-1]))/(len(e)-1))
            worst=max(errors)
            assert worst<EPS_MEAN[kind],(name,kind,'EPS mean error',worst)
            summary.append(dict(case=name,species=kind,max_node_time_mean_error=worst,
                max_instantaneous_error=max(abs(f['nodes'][n][kind]-ref[int(f['time_s'])][n]) for f in frames for n in nodes),
                final_max_error=max(abs(frames[-1]['nodes'][n][kind]-ref[int(frames[-1]['time_s'])][n]) for n in nodes),limit=EPS_MEAN[kind]))


def main():
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--library',type=Path,required=True);p.add_argument('--output',type=Path)
    a=p.parse_args();binary=a.binary.resolve();validator=binary.with_name('staci_quality_validate');library=a.library.resolve();summary=[]
    with tempfile.TemporaryDirectory(prefix='staci-general-native-') as tmp:
        root=Path(tmp)
        for scenario,mode,horizon in [('mix','equilibrium',86400),('mix','steady',7200),('varying','eps',7200),('controlled','eps',7200),('tank','eps',7200)]:
            refs={};inp=None
            for kind in KINDS:
                inp,ref=native(library,root/f'{scenario}-{mode}-{kind}-native',kind,scenario,horizon)
                refs[kind]=values(ref,kind)
                # Audit native time resolution independently of STACI tolerances.
                _,ref2=native(library,root/f'{scenario}-{mode}-{kind}-native2',kind,scenario,horizon,2)
                v2=values(ref2,kind)
                delta=max(sum(abs(refs[kind][t][n]-v2[t][n]) for t in refs[kind])/len(v2) for n in next(iter(v2.values())))
                assert delta<EPS_MEAN[kind]*.1,(kind,'native timestep sensitivity',delta)
                cfg=control(inp,[kind],scenario,mode,horizon)
                frames,rec=solve(binary,validator,root/f'{scenario}-{mode}-{kind}',cfg)
                flow_error=max(abs(f['links'][n]['flow_m3s']-ref['frames'][int(f.get('hydraulic_state_time_s',f['time_s']))]['links'][n]['flow_m3s']) for f in frames for n in f['links'])
                assert flow_error<1e-7,(scenario,kind,'hydraulic forcing differs',flow_error)
                compare(frames,{kind:refs[kind]},mode,summary,f'{scenario}-{mode}-{kind}')
                legacy=solve_legacy(binary,root/f'{scenario}-{mode}-{kind}-legacy',inp,kind,scenario,mode,horizon)
                compare(legacy,{kind:refs[kind]},mode,summary,f'{scenario}-{mode}-{kind}-legacy')
                print('PASS',scenario,mode,kind,flush=True)
                # A one-species user-defined model uses precisely the same contract.
                cfg['case_type']='multispecies'
                other,_=solve(binary,validator,root/f'{scenario}-{mode}-{kind}-user',cfg)
                assert frames==other,'case_type changed numerical results'
            if mode=='equilibrium':
                cfg=control(inp,KINDS,scenario,mode,horizon)
                frames,_=solve(binary,validator,root/f'{scenario}-{mode}-multi',cfg)
                compare(frames,refs,mode,summary,f'{scenario}-{mode}-multi')
            else:
                # Simultaneous independent source labels: compare EACH species
                # to its own native TRACE run (including unlabelled initial water).
                cfg=control(inp,['tracer'],scenario,mode,horizon)
                cfg['case_type']='multispecies'
                sp=copy.deepcopy(cfg['model']['species'][0]);sp['name']='tracer2'
                cfg['model']['species'].append(sp)
                cfg['model']['reactions']['tracer2']='0'
                cfg['model']['tank_reactions']['tracer2']='0'
                for n in (['R1'] if scenario=='tank' else ['R1','R2']):
                    cfg['boundary_conditions'].append(dict(node_id=n,species='tracer2',value=50 if scenario=='tank' else 100 if n=='R2' else 0))
                frames,_=solve(binary,validator,root/f'{scenario}-{mode}-multi',cfg)
                compare(frames,{'tracer':refs['tracer']},mode,summary,f'{scenario}-{mode}-multi-R1')
                if scenario=='tank':
                    second={t:{n:v*.5 for n,v in vals.items()} for t,vals in refs['tracer'].items()}
                else:
                    w=root/f'{scenario}-{mode}-native-R2';w.mkdir()
                    f=w/'network.inp';f.write_text(network('tracer',scenario,horizon).replace('TRACE R1','TRACE R2'))
                    ref=simulate(library,f,w);assert ref['quality_status']=='available' and not ref['warnings']
                    second=values(ref,'tracer')
                mapped=[dict(time_s=f['time_s'],nodes={n:{'tracer':v['tracer2']} for n,v in f['nodes'].items()}) for f in frames]
                compare(mapped,{'tracer':second},mode,summary,f'{scenario}-{mode}-multi-R2')
                print('PASS',scenario,mode,'multispecies source labels',flush=True)
        # Retain the original stricter settled-pipe scalar acceptance limits.
        for kind,limit in [('water_age',10.),('chlorine',.0001)]:
            inp,ref=native(library,root/f'pipe-{kind}-native',kind,'pipe',7200)
            cfg=control(inp,[kind],'pipe','eps',7200)
            cfg['model']['species'][0]['initial']=1 if kind=='chlorine' else 0
            frames,_=solve(binary,validator,root/f'pipe-{kind}',cfg)
            vals=values(ref,kind)
            error=max(abs(f['nodes']['J'][kind]-vals[int(f['time_s'])]['J']) for f in frames if f['time_s']>=3600)
            assert error<limit,(kind,'original settled-pipe tolerance',error)
            summary.append(dict(case='settled-pipe',species=kind,max_error=error,limit=limit))
        # Matched first-order wall kinetics with film resistance disabled in EPANET.
        for mode,horizon in [('eps',7200),('equilibrium',86400)]:
            inp,ref=native(library,root/f'wall-{mode}-native','chlorine','mix',horizon,wall=True)
            frames,_=solve(binary,validator,root/f'wall-{mode}',control(inp,['chlorine'],'mix',mode,horizon,wall=True))
            compare(frames,{'chlorine':values(ref,'chlorine')},mode,summary,f'wall-{mode}')
            legacy=solve_legacy(binary,root/f'wall-{mode}-legacy',inp,'chlorine','mix',mode,horizon,wall=True)
            compare(legacy,{'chlorine':values(ref,'chlorine')},mode,summary,f'wall-{mode}-legacy')
    if a.output:
        a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));print('PASS: native TRACE/AGE/chlorine, EPS fronts, mixing, tanks, steady plateau, wall loss and common multispecies controls')

if __name__=='__main__':main()
