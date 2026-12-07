"""Consumption balancing changes the preferred cut, in both boundary modes."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from xml.sax.saxutils import escape

binary = str(Path(sys.argv[1]).resolve())
model = '''[JUNCTIONS]
A 0 6
B 0 1
C 0 1
D 0 1
E 0 3
[RESERVOIRS]
R 40
[VALVES]
V0 R A 100 TCV 0 0
V1 A B 100 TCV 0 0
V2 B C 100 TCV 0 0
V3 C D 100 TCV 0 0
V4 D E 100 TCV 0 0
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
'''
with tempfile.TemporaryDirectory(prefix='staci demand balance ') as temp:
    root = Path(temp)
    def run(label, balance=None, mode='any_link', text=model, fail=False, xml=False):
        work=root/label;work.mkdir()
        inp=work/'network.inp';inp.write_text(text)
        cfg=dict(fname=str(inp),global_debug_level=0,n_comm=2,weight_type='topology',
                 weight_type_mod='diameter',logfilename='split.log',obj_type='modularity',
                 popsize=30,ngen=30,pmut=.25,pcross=.8,cut_mode=mode)
        if balance is not None:cfg['balance_type']=balance
        settings=work/('settings.xml' if xml else 'settings.json')
        settings.write_text('<settings>'+''.join(f'<{k}>{escape(str(v))}</{k}>' for k,v in cfg.items())+'</settings>' if xml else json.dumps(cfg))
        p=subprocess.run([binary,'--settings',str(settings),'--seed','12345'],cwd=work,capture_output=True,text=True,timeout=60)
        assert inp.read_text()==text
        if fail:
            assert p.returncode==2 and ('SPLIT.DEMAND_BALANCE' in p.stderr or 'INPUT.CONFIG' in p.stderr),(p.returncode,p.stderr)
            assert not (work/'membership.txt').exists()
            return
        assert p.returncode==0,(p.returncode,p.stdout,p.stderr)
        groups={frozenset(x.strip() for x in line.split(';')[1:] if x.strip()) for line in (work/'membership.txt').read_text().splitlines() if line.startswith('#')}
        assert set.union(*(set(g) for g in groups))=={'R','A','B','C','D','E'}
        return groups
    expected={frozenset({'R','A'}),frozenset({'B','C','D','E'})}
    for mode in ('any_link','valves_only'):
        default=run(mode+'-default',mode=mode)
        assert default==run(mode+'-degree','degree',mode)
        assert default!=expected
        assert run(mode+'-demand','demand',mode)==expected
    assert run('xml','demand',xml=True)==expected
    # The DEMANDS section replaces A's primary demand. Patterns do not change base balancing.
    categories=model.replace('A 0 6','A 0 600').replace('[OPTIONS]','[DEMANDS]\nA 2 P1 first\nA 4 P2 second\n[PATTERNS]\nP1 30\nP2 0.1\n[OPTIONS]')
    assert run('categories','demand',text=categories)==expected
    scaled=model.replace('UNITS LPS','UNITS LPS\nDEMAND MULTIPLIER 7')
    assert run('multiplier','demand',text=scaled)==expected
    zero=model
    for node,value in [('A',6),('B',1),('C',1),('D',1),('E',3)]:zero=zero.replace(f'{node} 0 {value}',f'{node} 0 0')
    run('zero','demand',text=zero,fail=True)
    run('injection','demand',text=zero.replace('A 0 0','A 0 -6'),fail=True)
    run('bad-option','invalid',fail=True)
print('Demand balance checks passed')
