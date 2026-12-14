"""Read-only audit of all reused and expanded peptide docking outputs."""
from collections import Counter
import json
from pathlib import Path
import sys
from audit_a5b1_restraint_metal import sha,dump,psf_atoms
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from run_a5b1_native_start_diagnostic import dynamics_steps
import a5b1_candidate_robustness as r


def chemical_signature(path):
    rows=psf_atoms(path);d=MMCIF2Dict(path)
    ids={x['id']:(int(x['residue_id']),x['atom_name']) for x in rows}
    properties={ids[x['id']]:(x['residue_name'],x['chemical_type'],float(x['charge'])) for x in rows}
    bonds={tuple(sorted((ids[a],ids[b]))) for a,b in zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]']) if a in ids and b in ids}
    return properties,bonds


def cache_completed():
    """Evaluate completed outputs while the remaining fixed jobs run; no selection."""
    root=r.ROOT;read=r.read;r.check_frozen()
    reference=r.atoms(root/'common/receptor_haddock.pdb')
    mapping={x['new_number']:x for x in read(r.ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    dest=root/'metrics';dest.mkdir(exist_ok=True)
    rows=read(root/'reused_results.json')+[read(p) for p in (root/'jobs').glob('*/result.json')]
    count=0
    for x in rows:
        path=dest/(x['job']+'.json')
        if path.exists():continue
        assert sha(Path(x['output']))==x['output_sha256']
        dump(path,r.measure(x,reference,mapping));count+=1
    metrics=[read(p) for p in dest.glob('*.json')]
    print(json.dumps(dict(newly_checked=count,cached=len(metrics),geometry_failures=sum(not x['geometry_passed'] for x in metrics)),ensure_ascii=False),flush=True)


def main():
    root=r.ROOT;read=r.read;f=r.check_frozen();parent=read(root/'frozen_parent.json')
    rows=read(root/'all_metrics.json');poses=read(root/'poses.json');expected={p['job']:p for p in poses};summary=read(root/'summary.json')
    all_parent_ok=all(sha(Path(p))==h for p,h in parent['parent_files'].items())
    sources_ok=all(sha(Path(p))==h for p,h in parent['sources'].items())
    checks=dict(total_432=len(rows)==432,unique_432=len({x['job'] for x in rows})==432,
        every_candidate_48=Counter(x['index'] for x in rows)=={i:48 for i in range(1,10)},
        every_candidate_36_new=Counter(x['index'] for x in rows if not x['reused'])=={i:36 for i in range(1,10)},
        reused_108=sum(x['reused'] for x in rows)==108,parent_artifacts_unchanged=all_parent_ok,sources_unchanged=sources_ok,
        original_26_preserved=all(x['matches'] for x in r.ex.preserved()),
        prepared_36_passed=len(read(root/'shape_manifest.json'))==36 and all(x['passed'] for x in read(root/'shape_manifest.json')),
        source_and_protocol_frozen=True,method_flags_not_promoted=not summary['method_validated'] and not summary['Gal3_function_proven'])
    checks['identical_CNS_input_to_parent']=sha(root/'common/candidate.inp')==sha(r.PARENT/'common/candidate.inp')
    checks['same_chemical_topology_across_four_shapes']=all(
        all(chemical_signature(root/'common'/f'c{i:02}_s{s}.psf')==chemical_signature(root/'common'/f'c{i:02}_s1.psf') for s in (2,3,4))
        for i in range(1,10))
    evidence=[]
    for x in rows:
        case=(r.PARENT if x['reused'] else root)/'jobs'/x['job'];p=expected[x['job']]
        sup=read(case/'supervision.json');inp=case/'run/3_flexref/flexref_1.inp';log=(case/'stdout.log').read_text()
        comp=x['components'];manual=comp['vdw']+.2*comp['elec']+comp['desolv']
        ok=(sup['returncode']==0 and not sup['timed_out'] and sha(inp)==sha(root/'common/candidate.inp')
            and sha(Path(p['path']))==p['sha256'] and sha(Path(p['psf']))==p['psf_sha256']
            and sha(Path(x['output']))==x['output_sha256'] and sha(Path(x['raw_output']))==x['raw_output_sha256']
            and dynamics_steps(log)==0 and abs(manual-x['score'])<.02 and abs(comp['air'])<1e-6
            and x['context_max_atom_shift_A']<=.003)
        evidence.append(dict(job=x['job'],reused=x['reused'],passed=bool(ok),seconds=sup['elapsed_seconds']))
    checks['all_432_runtime_checks']=all(x['passed'] for x in evidence)
    checks['exactly_324_new_CNS_outputs']=len(list((root/'jobs').glob('*/run/3_flexref/flexref_1.pdb')))==324
    all_keys={(shape,reg,orientation*90) for shape in range(1,5) for reg in r.REGIONS for orientation in range(4)}
    checks['identical_shape_region_orientation_grid']=all({(p['shape'],p['region'],p['rotation']) for p in poses if p['index']==i}==all_keys for i in range(1,10))
    result=dict(checks=checks,all_passed=all(checks.values()),parent_file_count=len(parent['parent_files']),runtime=evidence,
        new_active_job_seconds=sum(x['seconds'] for x in evidence if not x['reused']),new_reference_runs=0)
    dump(root/'final_verification.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='runtime'},ensure_ascii=False),flush=True)
    if not result['all_passed']:sys.exit(1)


if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='cache':cache_completed()
    else:main()
