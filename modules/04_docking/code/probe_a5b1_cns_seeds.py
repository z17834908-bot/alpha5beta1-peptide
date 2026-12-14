"""Check actual CNS random streams before claiming repeated independent starts."""
import argparse
import json
from pathlib import Path
import re
import subprocess


def probe(executable, base_seeds, sampling, output):
    output.mkdir(parents=True,exist_ok=False)
    requested = [base+i for base in base_seeds for i in range(1,sampling+1)]
    if len(set(requested)) != len(requested):
        raise ValueError('Overlapping model seed ranges')
    chunks = []
    for seed in requested:
        chunks.append(f'evaluate ($seed={seed})\nset seed=$seed end\n'
                      'evaluate ($x=random())\nevaluate ($y=random())\nevaluate ($z=random())\n'
                      f'display SEEDPROBE {seed} $x $y $z\n')
    code = ''.join(chunks)+'stop\n'
    (output/'probe.inp').write_text(code)
    proc = subprocess.run([str(executable)],input=code,text=True,capture_output=True,timeout=30)
    (output/'stdout.log').write_text(proc.stdout)
    (output/'stderr.log').write_text(proc.stderr)
    rows = []
    for line in proc.stdout.splitlines():
        match = re.match(r'^SEEDPROBE\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$',line)
        if match:
            rows.append({'requested_seed':int(match[1]),'first_three_random_values':[float(match[i]) for i in (2,3,4)]})
    fingerprints = [tuple(r['first_three_random_values']) for r in rows]
    result = {'base_seeds':base_seeds,'sampling_per_base':sampling,'requested_models':len(requested),
              'reported_streams':len(rows),'distinct_stream_fingerprints':len(set(fingerprints)),
              'passed':proc.returncode==0 and len(rows)==len(requested) and len(set(fingerprints))==len(rows),
              'rows':rows}
    (output/'seed_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'}))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',type=Path,required=True)
    p.add_argument('--base-seeds',type=int,nargs='+',required=True)
    p.add_argument('--sampling',type=int,default=64)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    probe(args.executable,args.base_seeds,args.sampling,args.output)
