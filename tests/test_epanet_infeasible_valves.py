"""Distinguish isolated-link warnings from valve conflicts and numerical failure."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

p = argparse.ArgumentParser()
p.add_argument('--binary', type=Path, required=True)
a = p.parse_args()
root = Path(__file__).parent / 'public_networks'
cases = [
 ('wntr/wntr/tests/networks_for_testing/fcv_open_no_downstream_sources.inp', 'HYDRAULICS.VALVE_CONSTRAINT', 'VALVE'),
 ('wntr/wntr/tests/networks_for_testing/prv_closed_no_upstream_sources.inp', 'HYDRAULICS.VALVE_CONSTRAINT', 'VALVE'),
 ('owa/epanet-tests/valves/2fcvs.inp', 'HYDRAULICS.VALVE_CONSTRAINT', '44'),
 ('wntr/wntr/tests/networks_for_testing/io.inp', 'EPANET.POWER_PUMP_DEAD_END', 'pump2'),
]
with tempfile.TemporaryDirectory(prefix='staci physical constraints ') as tmp:
 for path, code, element in cases:
  for tolerance in ('0.0001', '1e-12'):
   work = Path(tmp) / (Path(path).stem + tolerance)
   work.mkdir()
   net = work / Path(path).name
   shutil.copy2(root / path, net)
   digest = hashlib.sha256(net.read_bytes()).hexdigest()
   run = subprocess.run([str(a.binary.resolve()), '-s', str(net),
       '--head-tolerance-m', tolerance, '--max-iterations', '1000'],
       cwd=work, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, timeout=30)
   records = [json.loads(line) for line in (work / 'staci-diagnostics.jsonl').read_text().splitlines()]
   output = Path(str(net) + '.hydraulics.json')
   if Path(path).stem == 'prv_closed_no_upstream_sources':
    # Closed-link regularization permits a numerical solution but does not
    # establish water supply or physically defined heads in the isolated part.
    for warning_code, named_element in (
        ('HYDRAULICS.ISOLATED_COMPONENT', 'J2'),
        ('HYDRAULICS.REGULARIZED_CLOSED_FLOW', 'VALVE')):
     assert any(r.get('code') == warning_code and r.get('severity') == 'warning'
                and named_element in r.get('message', '') for r in records), (path, records)
    assert not any(r.get('code') == 'HYDRAULICS.VALVE_CONSTRAINT' for r in records), records
    assert output.exists(), (path, run.stderr)
    data = json.loads(output.read_text())
    assert data['links']['VALVE']['enabled'] is False
    assert {node for node, value in data['nodes'].items()
            if value['head_defined'] is False} == {'J2', 'J23', 'J3'}
    if tolerance == '0.0001':
     assert run.returncode == 0, (path, tolerance, run.stderr)
    else:
     # Tight solves may converge on some platforms. A numerical failure must
     # still be explicitly reported; never turn it into warning-only success.
     assert run.returncode in (0, 1), (path, tolerance, run.stderr)
    assert data['converged'] is (run.returncode == 0), (path, data)
    if run.returncode == 0:
     assert not any(r.get('severity') == 'error' for r in records), records
     assert any(r.get('code') == 'HYDRAULICS.NEGATIVE_PRESSURE'
                and r.get('severity') == 'warning' and 'J2' in r.get('message', '')
                for r in records), records
     assert records[-1]['error_count'] == 0
    else:
     assert any(r.get('code') == 'HYDRAULICS.NONCONVERGENCE'
                and r.get('severity') == 'error' for r in records), records
   else:
    assert run.returncode == 1, (path, tolerance, run.stderr)
    assert any(r.get('code') == code and element in r.get('message', '') for r in records), (path, records)
    assert not output.exists() or json.loads(output.read_text())['converged'] is False
   assert records[-1]['event'] == 'run_end' and records[-1]['exit_code'] == run.returncode
   assert hashlib.sha256(net.read_bytes()).hexdigest() == digest
print('PASS: isolated PRV warnings, undefined heads and convergence status verified; remaining valve/pump conflicts rejected at both tolerances.')
