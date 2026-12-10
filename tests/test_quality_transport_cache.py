"""Check cached transport ageing, reaction rebasing and overflow diagnostics."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix='staci-quality-cache-') as tmp:
        root = Path(tmp)
        inp = root / 'network.inp'
        inp.write_text('''[JUNCTIONS]
J 0 0
[RESERVOIRS]
R 50
[PIPES]
P R J 1000 100 120 0 CLOSED
[TIMES]
DURATION 24:00
HYDRAULIC TIMESTEP 0:30
[OPTIONS]
UNITS LPS
HEADLOSS H-W
QUALITY NONE
[END]
''')
        cases = [('age', 'water_age', None),
                 ('decay', 'chlorine', -1000),
                 ('growth', 'chlorine', 1000)]
        for name, kind, rate in cases:
            work = root / name
            work.mkdir()
            config = {
                'schema_version': 3, 'inp_name': str(inp),
                'case_type': kind, 'mode': 'eps',
                'tmax_s': 86400, 'dt_s': 1800,
                'output_folder': str(work / 'result'),
            }
            if kind == 'chlorine':
                config.update(initial_concentration_mg_l=1,
                              bulk_decay_per_day=rate,
                              wall_decay_m_per_day=0, sources=[])
            control = work / 'control.json'
            control.write_text(json.dumps(config))
            result = subprocess.run([str(binary), '--quality', str(control)],
                                    cwd=work, capture_output=True, text=True,
                                    timeout=30)
            if name == 'growth':
                assert result.returncode != 0, result.stdout
                assert 'finite concentration range' in result.stderr, result.stderr
                continue
            assert result.returncode == 0, result.stderr
            output = work / 'result/result-quality.jsonl'
            frames = [json.loads(line) for line in output.read_text().splitlines()][1:]
            assert frames[-1]['time_s'] == 86400
            for frame in frames:
                time_s = frame['time_s']
                value = frame['links']['P']['value']
                assert math.isfinite(value)
                expected = (time_s if kind == 'water_age'
                            else .001 * math.exp(rate * time_s / 86400))
                tolerance = max(1e-12, abs(expected) * 1e-11)
                assert abs(value - expected) <= tolerance, (name, time_s, value, expected)
    print('PASS: cached ageing, decay rebasing and stagnant-growth overflow diagnostics')


if __name__ == '__main__':
    main()
