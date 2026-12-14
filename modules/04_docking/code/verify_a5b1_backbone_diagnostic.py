"""Audit finite paired torsion probes without touching previous calculations."""
from collections import Counter
from datetime import datetime
import json
from pathlib import Path
import sys
import numpy as np
import a5b1_backbone_diagnostic as d
from run_a5b1_native_start_diagnostic import dynamics_steps


def cache_completed():
    d.check_frozen()
    reference=d.atoms(d.ROOT/'common/receptor_haddock.pdb')
    mapping={r['new_number']:r for r in d.read(d.ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    cache=d.ROOT/'metrics';cache.mkdir(exist_ok=True);count=0
    for p in sorted((d.ROOT/'jobs').glob('*/result.json')):
        row=d.read(p);dest=cache/(row['job']+'.json')
        if dest.exists():continue
        assert d.sha(Path(row['output']))==row['output_sha256']
        d.dump(dest,d.rb.measure(row,reference,mapping));count+=1
    print(json.dumps(dict(cached_total=len(list(cache.glob('*.json'))),new=count)),flush=True)


def main():
    frozen=d.check_frozen(prior=True);root=d.ROOT
    rows=d.read(root/'all_metrics.json');poses=d.read(root/'poses.json');summary=d.read(root/'summary.json')
    protocol=d.read(root/'protocol.json');parents=d.read(root/'parents.json')
    checks=dict(frozen_inputs_sources_and_prior=True,
        total_180=len(rows)==180,unique_180=len({r['job'] for r in rows})==180,
        equal_20_per_candidate=Counter(r['index'] for r in rows)=={i:20 for i in range(1,10)},
        four_controls_per_candidate=Counter(r['index'] for r in rows if r['variant']=='control')=={i:4 for i in range(1,10)},
        sixteen_probes_per_candidate=Counter(r['index'] for r in rows if r['variant']!='control')=={i:16 for i in range(1,10)},
        no_new_ranking=summary['new_all_nine_ranking'] is None,
        flags_not_promoted=not summary['method_validated'] and not summary['Gal3_function_proven'],
        original_26_preserved=len(d.ex.preserved())==26 and all(r['matches'] for r in d.ex.preserved()),
        identical_CNS_input=d.sha(root/'common/candidate.inp')==d.sha(d.PARENT/'common/candidate.inp'),
        poses_frozen=d.sha(root/'poses.json')==d.read(root/'frozen_starts.json')['poses_sha256'],
        failure_log_empty=d.read(root/'failures.json')==[],
        exactly_180_raw_outputs=len(list((root/'jobs').glob('*/run/3_flexref/flexref_1.pdb')))==180)
    manifest=d.read(d.ex.REPO/'docs/a5b1_chat_handoff_manifest_20261118.json')
    checks['handoff_all_source_hashes_unchanged']=all(d.sha(d.ex.local(r['path']))==r['sha256'] for r in manifest['source_files'])
    previous=d.read(d.PARENT/'all_metrics.json')
    expected=[]
    for idx in range(1,10):
        for shape in range(1,5):
            expected.append(min((r for r in previous if r['index']==idx and r['shape']==shape and r['contact_qualified']),key=lambda r:(r['score'],r['job']))['job'])
    checks['parents_follow_frozen_selection']=[r['job'] for r in parents]==expected
    variants={r['label'] for r in protocol['variants']}
    checks['equal_shape_variant_grid']=all({(r['shape'],r['variant']) for r in rows if r['index']==idx}=={(s,v) for s in range(1,5) for v in variants} for idx in range(1,10))
    runtimes=[]
    for row in rows:
        case=root/'jobs'/row['job'];sup=d.read(case/'supervision.json');start=d.read(case/'started.json')
        log=(case/'stdout.log').read_text();comp=row['components']
        score_check=d.ex.score_reproduction(Path(row['raw_output']))
        ok=(sup['returncode']==0 and not sup['timed_out'] and dynamics_steps(log)==0
            and d.sha(case/'run/3_flexref/flexref_1.inp')==d.sha(root/'common/candidate.inp')
            and d.sha(Path(row['path']))==row['sha256'] and d.sha(Path(row['psf']))==row['psf_sha256']
            and d.sha(Path(row['output']))==row['output_sha256'] and d.sha(Path(row['raw_output']))==row['raw_output_sha256']
            and score_check['passed'] and abs(comp['air'])<1e-6
            and row['context_max_atom_shift_A']<=.003
            and datetime.fromisoformat(start['UTC'])>datetime.fromisoformat(protocol['frozen_UTC']))
        runtimes.append(dict(job=row['job'],passed=bool(ok),seconds=sup['elapsed_seconds'],score_reproduction=score_check))
    checks['all_180_runtime_and_provenance']=all(r['passed'] for r in runtimes)
    checks['invalid_geometry_not_qualified']=all(not r['contact_qualified'] or r['geometry_passed'] for r in rows)
    control=[p for p in poses if p['variant']=='control']
    checks['controls_resume_parent_endpoint']=all(np.max(np.abs(d.backbone(p['path'])-d.backbone(p['parent_output'])))<=.00101 for p in control)
    paired=d.read(root/'paired_metrics.json')
    checks['all_144_probes_in_analysis']=len(paired)==144 and {r['job'] for r in paired}=={r['job'] for r in rows if r['variant']!='control'}
    result=dict(checks=checks,all_passed=all(checks.values()),prior_files_checked=len(frozen['prior']),
        archived_source_files_checked=len(manifest['source_files']),runtime=runtimes,
        cumulative_job_seconds=sum(r['seconds'] for r in runtimes),new_reference_calculations=0,
        verification_script_sha256=d.sha(Path(__file__)))
    d.dump(root/'final_verification.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='runtime'},ensure_ascii=False),flush=True)
    if not result['all_passed']:sys.exit(1)


if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='cache':cache_completed()
    else:main()
