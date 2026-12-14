"""Audit input/output hashes, matched hydration starts, reference-independent score and usage limits."""
import numpy as np
from pathlib import Path
from scipy.spatial.distance import cdist
from audit_a5b1_restraint_metal import psf_atoms
from a5b1_reference_ranking_check import score_reproduction
from validate_7nxd_hydration import ROOT,DRY_PSF,PREVIOUS,REPEAT,pilot,evaluation,sha,read,dump


def main():
    old=read(PREVIOUS/'paired_starts.json')+read(REPEAT/'diagnostic_inputs.json')
    original={p['sha256']:Path(p['path']) for p in old}
    def water(l):
        return l[21]=='A' and l[17:20]=='HOH'
    for comparison in read(ROOT/'development.json'):
        hydrated=pilot.atom_lines(Path(comparison['wet_start']))
        assert [l for l in hydrated if not water(l)]==pilot.atom_lines(original[comparison['dry_sha256']])
        assert sum(water(l) for l in hydrated)==6
    dry=psf_atoms(DRY_PSF)
    wet=psf_atoms(ROOT/'wet_receptor.psf')
    assert wet[:len(dry)]==dry
    extra=wet[len(dry):]
    assert len(extra)==6 and all(a['residue_name']=='HOH' and a['segment_id']=='A' for a in extra)
    assert abs(sum(float(a['charge']) for a in extra))<1e-6
    hashes={}
    receipts=sorted(ROOT.rglob('jobs/*/result.json'))
    for path in receipts:
        r=read(path)
        for name,checksum in [('path','sha256'),('output','output_sha256'),('raw_output','raw_output_sha256'),('psf','psf_sha256')]:
            f=Path(r[name])
            if r[name] not in hashes:
                hashes[r[name]]=sha(f)
            assert hashes[r[name]]==r[checksum],f
        c=r['components']
        assert abs(c['air'])<.001
        check=score_reproduction(Path(r['raw_output']))
        assert check['passed'],(path,check)
    rec,_,_=evaluation.read_receptor()
    epitope=np.stack([p for (i,n),p in rec.items() if i in (197,198) and not n.startswith('H')])
    site=[]
    for pair in read(ROOT/'cyclic/paired.json'):
        r=pair['positive']
        lines=[l for l in pilot.atom_lines(Path(r['pose'])) if l[21]=='B' and not l[12:16].strip().startswith('H')]
        site.append(dict(seed=r['seed'],min_peptide_to_S197_W198_A=float(cdist(pilot.coordinates(lines),epitope).min())))
    prior=read(pilot.ex.REPO/'docs/a5b1_candidate_handoff_manifest_20261117.json')['candidates']
    models=[dict(seq=c['sequence'],length=c['length_aa'],has_rgd=c['contains_RGD']) for c in prior]
    assert len(models)==9 and not any(c['has_rgd'] for c in models)
    finals=read(ROOT/'final_repeat.json')
    samples={s:sum(all(v['joint_and_contacts'] for v in p['structures'][s].values()) for p in finals)
             for s in ('GRGDSP','RGDNP')}
    decision=dict(final_seed_strict_poses=samples,final_energy_pairs=sum(p['passed'] for p in finals),
        nonrgd_pairs=sum(p['passed'] for p in read(ROOT/'cyclic/paired.json')),
        pose_supported=all(n>=2 for n in samples.values()),general_potency_ranking_supported=False)
    cyclic_pairs=read(ROOT/'cyclic/paired.json')
    chosen={p[k]['job'] for p in cyclic_pairs for k in ('positive','negative') if p[k]}
    extreme=[dict(job=r['job'],score=r['score'],qualified=r['qualified'],selected=r['job'] in chosen)
             for r in read(ROOT/'cyclic/outcomes.json') if abs(r['score'])>100000]
    dump(ROOT/'delivery_audit.json',dict(verified_jobs=len(receipts),unique_files_hashed=len(hashes),
        matched_hydration_starts=len(original),added_water_atoms=len(extra),project_candidates=models,
        nonrgd_mutation_region=site,extreme_cyclic_scores=extreme,decision=decision,
        protocols={p.name:sha(p) for p in [ROOT/'protocol.json',ROOT/'budget_repeat_protocol.json',
                 ROOT/'final_repeat_protocol.json',ROOT/'cyclic/protocol.json']}))
    print(len(receipts),len(hashes),site,decision,flush=True)


if __name__=='__main__':
    main()
