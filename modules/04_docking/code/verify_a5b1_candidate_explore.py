"""Read-only provenance, runtime and fair-budget checks for candidate exploration."""
from collections import Counter
import json
from pathlib import Path
import re
import sys

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from audit_a5b1_restraint_metal import sha, dump, psf_atoms
from run_a5b1_native_start_diagnostic import dynamics_steps
import a5b1_candidate_explore as ex


def verify():
    root=ex.ROOT; read=ex.read
    rows=read(root/'all_metrics.json');poses=read(root/'poses.json');summary=read(root/'summary.json')
    frozen=read(root/'frozen_run.json');sources=read(root/'frozen_sources.json')
    source_checks={p:sha(Path(p))==h for p,h in sources['files'].items() if Path(p).name!='a5b1_candidate_explore.py'}
    checks=dict(total_completed=len(rows)==108,unique_jobs=len({r['job'] for r in rows})==108,
        equal_twelve_per_candidate=Counter(r['index'] for r in rows)=={i:12 for i in range(1,10)},
        fixed_protocol=sha(root/'protocol.json')==frozen['protocol_sha256'],fixed_starts=sha(root/'poses.json')==frozen['poses_sha256'],
        fixed_execution_source=sha(ex.REPO/'scripts/a5b1_candidate_explore.py')==frozen['execution_source_sha256'],
        fixed_common=all(sha(Path(p))==h for p,h in frozen['common'].items()),original_sources_unchanged=all(source_checks.values()),
        preserved_26=all(r['matches'] for r in ex.preserved()),method_not_validated=not summary['validated_method'])
    topologies=[r for p in (root/'topology').glob('*/audit.json') for r in read(p)]
    checks['all_18_topologies_passed']=len(topologies)==18 and all(r['passed'] for r in topologies)
    checks['zero_peptide_disulfides']=all(r['disulfides']==0 for r in topologies)
    checks['fourteen_bonds_each']=all(r['peptide_bonds']==14 for r in topologies)
    expected_map={p['job']:p for p in poses}
    runtime=[]
    for r in rows:
        case=root/'jobs'/r['job'];supervision=read(case/'supervision.json');started=read(case/'started.json')
        inp=case/'run/3_flexref/flexref_1.inp';log=(case/'stdout.log').read_text()
        text=inp.read_text();p=expected_map[r['job']]
        components=r['components'];manual=components['vdw']+.2*components['elec']+components['desolv']
        runtime.append(dict(job=r['job'],passed=(supervision['returncode']==0 and not supervision['timed_out']
            and sha(inp)==started['input_sha256']==sha(root/'common/candidate.inp')
            and sha(Path(p['path']))==p['sha256'] and sha(Path(r['raw_output']))==r['raw_output_sha256']
            and sha(Path(r['output']))==r['output_sha256'] and dynamics_steps(log)==0
            and all(x not in text for x in ('site_prior.tbl','metal_lower_bounds.tbl','@MODULE:restrain-ions.cns','@MODULE:covalions.cns'))
            and text.count('fix sele=(segid A) end')==2 and 'eval ($nemsteps=500)' in text
            and abs(components['air'])<1e-6 and abs(manual-r['score'])<.02 and r['context_max_atom_shift_A']<=.003),
            elapsed_seconds=supervision['elapsed_seconds'],score_recomputed=manual,
            initial_ligand_topology_residues=len({x['residue_id'] for x in psf_atoms(Path(p['psf']))})))
    checks['all_108_runtime_checks']=all(r['passed'] and r['initial_ligand_topology_residues']==15 for r in runtime)
    d=MMCIF2Dict(ex.REF/'4WK2.cif')
    cif_info={k:v for k,v in d.items() if k.startswith(('_struct.title','_struct_ref_seq.','_struct_ref.'))}
    resource=dict(total_active_job_seconds=sum(r['elapsed_seconds'] for r in runtime),peak_RSS_bytes=max(read(p)['RSS_peak_bytes'] for p in (root/'jobs').glob('*/supervision.json')))
    ref=read(ex.BASE/'peptide_runs/a5b1-relax-before-rank-20261117/summary.json')
    reference_check=dict(source='archived summary, no new reference computation',top1=ref['score_top1'],source_sha256=sha(ex.BASE/'peptide_runs/a5b1-relax-before-rank-20261117/summary.json'))
    result=dict(checks=checks,all_passed=all(checks.values()),source_checks=source_checks,runtime=runtime,cif_metadata=cif_info,
        resources=resource,reference_readonly_check=reference_check,production_outputs=108,
        interrupted_preoutput_attempts=len(read(root/'timeout_recovery.json')['failed_preoutput_attempts']))
    dump(root/'final_verification.json',result)
    print(json.dumps(dict(checks=checks,all_passed=result['all_passed'],resources=resource,cif_metadata=cif_info),ensure_ascii=False),flush=True)
    if not result['all_passed']:sys.exit(1)


if __name__=='__main__':verify()
