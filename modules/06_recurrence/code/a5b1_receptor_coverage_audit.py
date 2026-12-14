"""Sequence-grounded receptor coverage audit; no docking or modification of inputs."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import urllib.request

import numpy as np
from Bio import Align, SeqIO
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree

BASE=Path('/mnt/e/生物信息学')
REPO=BASE/'Script'
ROOT=BASE/'peptide_runs/a5b1-receptor-coverage-audit-20261118'
SEQDIR=BASE/'小肽项目_三人协作资料包_2026-11-06/shared/inputs_20261106/sequences'
OLD=BASE/'peptide_runs/a5b1-backbone-diagnostic-20261118'
MANIFEST=REPO/'docs/a5b1_chat_handoff_manifest_20261118.json'
FULL=BASE/'α5β1_完整三链验证_核心代码_20261113'
PDB_IDS=('7NXD','7NWL','9P6S')


def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def dump(p,obj):Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def local(p):return Path(str(p).replace('E:/','/mnt/e/').replace('E:\\','/mnt/e/').replace('\\','/'))
def fasta(p):return str(SeqIO.read(p,'fasta').seq)
def aa(res):return seq1(res.resname,custom_map={'HSE':'H','HSD':'H','MSE':'M'})
def protein(chain):return [r for r in chain if r.id[0]==' ' and 'CA' in r]
def heavy(res):return [a for a in res.get_atoms() if a.element not in ('H','D')]
def ranges(nums):
    nums=sorted(set(nums));parts=[]
    for n in nums:
        if not parts or n!=parts[-1][-1]+1:parts.append([n])
        else:parts[-1].append(n)
    return ','.join(str(p[0]) if len(p)==1 else f'{p[0]}-{p[-1]}' for p in parts)


def initialize():
    ROOT.mkdir(exist_ok=False);(ROOT/'sources').mkdir()
    protocol=dict(date='2026-11-18',frozen_UTC=datetime.now(timezone.utc).isoformat(),scope='Read-only audit of all nine IDs and 18 historical poses; no new binding ranking or docking.',
        mapping='Exact target sequence substring in canonical sequence; historical receptor must exactly equal target input. Current head mapping verified per residue against canonical sequence.',
        contact='Original prediction heavy-atom residue pairs <=5 A; map both seeds without selecting by scores.',
        confidence='Report peptide pLDDT and directional contact PAE, not global ipTM as binding validation.',
        structure_panel=list(PDB_IDS),panel_scope='Three verified human experimental entries, non-exhaustive. Construct sequence length is not observed coordinate coverage.',
        predicted_context='Existing full ectodomain seed20261112 receptor only; companion seed20261113 inspected as uncertainty evidence, not silently substituted.',
        transfer='Fit shared receptor CA anchors within 10 A of original contact-residue CA positions. Require >=8 anchors and local CA RMSD<=2 A before obstruction interpretation; this is a frame-quality diagnostic, not binding validation.',
        obstruction='Transferred historical peptide: additional protein heavy atoms outside source target fragment within 2 A; count severe <1.6 A separately. Absence of overlap is not biological accessibility; glycans, membrane and missing coordinates remain limitations.',
        original_geometry='Historical peptides have previously identified bad geometry; transfers are location diagnostics, never new docking-ready complexes.',
        method_validated=False,new_docking_runs=0,new_MD_runs=0)
    dump(ROOT/'protocol.json',protocol)
    files={MANIFEST,REPO/'config/a5b1_retained_candidates_20261114.fasta',REPO/'config/a5b1_screening_gate_20261114.json',OLD/'summary.json',OLD/'protocol.json',OLD/'final_verification.json'}
    files.update(SEQDIR.glob('*.fasta'))
    for c in read(MANIFEST)['candidates']:
        arm=Path(c['historical_chains'][0]['original_prediction_path']).name.split('_s')[0]
        files.add(BASE/'peptide_runs/a5b1-20261112/runtime_configs'/f'{arm}.json')
        for h in c['historical_chains']:
            for k in ('peptide_path','original_prediction_path','original_score_path'):files.add(local(h[k]))
    for r in read(OLD/'results.json'):
        files.update(Path(r[k]) for k in ('output','raw_output'))
    files.update(Path(p) for p in read(OLD/'frozen_sources.json')['prior'])
    files.update(FULL.glob('results/compact-cuda_async-v3-full*/*.pdb'))
    files.update(FULL.glob('results/compact-cuda_async-v3-full*/*.json'))
    files.add(FULL/'reports/a5b1_full_local_rerun_report_20261113.md')
    dump(ROOT/'frozen_sources.json',{str(p):sha(p) for p in sorted(files)})
    print(json.dumps(dict(frozen_files=len(files))),flush=True)


def fetch():
    receipts=[]
    for pid in PDB_IDS:
        for suffix,url in [('cif',f'https://files.rcsb.org/download/{pid}.cif'),('entry.json',f'https://data.rcsb.org/rest/v1/core/entry/{pid}')]:
            dest=ROOT/'sources'/f'{pid}.{suffix}'
            if not dest.exists():
                req=urllib.request.Request(url,headers={'User-Agent':'a5b1-local-coverage-audit/1.0'})
                with urllib.request.urlopen(req,timeout=60) as response:dest.write_bytes(response.read())
            receipts.append(dict(path=str(dest),url=url,sha256=sha(dest),retrieved_UTC=datetime.now(timezone.utc).isoformat()))
            print(json.dumps(dict(downloaded=dest.name,bytes=dest.stat().st_size)),flush=True)
    dump(ROOT/'download_receipts.json',receipts)


def align_map(canonical,query):
    """Map observed sequence to canonical indices, preserving missing residues."""
    al=Align.PairwiseAligner();al.mode='global';al.match_score=3;al.mismatch_score=-4;al.open_gap_score=-6;al.extend_gap_score=-.5
    a=al.align(canonical,query)[0];mapping={};mismatches=[]
    for (ta,tb),(qa,qb) in zip(*a.aligned):
        for i,j in zip(range(int(ta),int(tb)),range(int(qa),int(qb))):
            mapping[j]=i+1
            if canonical[i]!=query[j]:mismatches.append(dict(canonical=i+1,expected=canonical[i],actual=query[j]))
    return mapping,mismatches


def experimental(canon):
    contexts=[];inventory=[]
    for pid in PDB_IDS:
        source=ROOT/'sources'/f'{pid}.cif';raw=MMCIF2Dict(source)
        model=MMCIFParser(QUIET=True).get_structure(pid,source)[0]
        entry=read(ROOT/'sources'/f'{pid}.entry.json')
        chains={};stats=[]
        # Author chains A/B are verified by direct sequence alignment, not name alone.
        for role,chid in [('a5','A'),('b1','B')]:
            residues=protein(model[chid]);sequence=''.join(aa(r) for r in residues)
            mp,mismatch=align_map(canon[role],sequence)
            assert len(mp)==len(residues) and len(mismatch)/len(residues)<.02,(pid,role,mismatch)
            refrows=[dict(zip([k.split('.',1)[1] for k in raw if k.startswith('_struct_ref_seq.')],v)) for v in zip(*(raw[k] for k in raw if k.startswith('_struct_ref_seq.')))]
            ref=next(r for r in refrows if r['pdbx_strand_id']==chid and r['pdbx_db_accession']==('P08648' if role=='a5' else 'P05556'))
            offset=int(ref['db_align_beg'])-int(ref['pdbx_auth_seq_align_beg'])
            assert all(not r.id[2].strip() for r in residues),(pid,'insertion code needs explicit mapping')
            disagreements=[dict(author_number=r.id[1],deposited_canonical=r.id[1]+offset,sequence_alignment_canonical=mp[i]) for i,r in enumerate(residues) if mp[i]!=r.id[1]+offset]
            # Repeated amino acids at unresolved gaps can give equally good sequence
            # alignments. Use the deposited UniProt mapping, then check identities.
            chainmap={r.id[1]+offset:r for r in residues};chains[role]=chainmap
            mismatch=[dict(canonical=n,expected=canon[role][n-1],actual=aa(r)) for n,r in chainmap.items() if canon[role][n-1]!=aa(r)]
            assert len(mismatch)/len(residues)<.02,(pid,role,mismatch)
            construct_index=raw['_entity_poly.pdbx_strand_id'].index(chid)
            construct=raw['_entity_poly.pdbx_seq_one_letter_code_can'][construct_index].replace('\n','').replace(' ','')
            stats.append(dict(role=role,author_chain=chid,observed_count=len(mp),observed_canonical_ranges=ranges(chainmap),mismatches=mismatch,
                construct_sequence_length=len(construct),deposited_UniProt_mapping_verified=True,canonical_offset_from_author_number=offset,sequence_alignment_disagreements=disagreements,
                residue_mapping=[dict(canonical=k,author_number=r.id[1],insertion_code=r.id[2],name=r.resname) for k,r in chainmap.items()]))
        titles=raw.get('_struct.title',[''])[0]
        assembly_keys={k:raw[k] for k in raw if k.startswith(('_pdbx_struct_assembly_gen.','_pdbx_struct_oper_list.'))}
        inventory.append(dict(pdb=pid,title=titles,resolution_A=entry['rcsb_entry_info'].get('resolution_combined'),
            chains=stats,other_chain_ids=[ch.id for ch in model if ch.id not in ('A','B')],
            glycan_residues=Counter(r.resname for r in model.get_residues() if r.resname in ('NAG','BMA','MAN','FUC','GAL','SIA')),
            assembly_metadata=assembly_keys,source_sha256=sha(source)))
        contexts.append(dict(id=pid,chains=chains,model=model,experimental=True))
    dump(ROOT/'experimental_inventory.json',inventory)
    return contexts


def full_predictions(canon):
    inventories=[];context=None
    for p in sorted(FULL.glob('results/compact-cuda_async-v3-full*/*.pdb')):
        model=PDBParser(QUIET=True).get_structure(p.stem,p)[0];chains={};chainstats=[]
        for role,chid,start,end in [('a5','A',42,995),('b1','B',21,728)]:
            rs=protein(model[chid]);assert ''.join(aa(r) for r in rs)==canon[role][start-1:end]
            chains[role]={start+i:r for i,r in enumerate(rs)}
            chainstats.append(dict(role=role,count=len(rs),range=[start,end],mean_CA_plddt=float(np.mean([r['CA'].bfactor for r in rs]))))
        inventories.append(dict(path=str(p),sha256=sha(p),chains=chainstats,selected_for_conditional_context='seed_20261112' in p.name,
            caveat='No glycans/ions/membrane; prior full-system reference validation failed; no claim of validated interdomain arrangement.'))
        if 'seed_20261112' in p.name:context=dict(id='AF_full_seed20261112',chains=chains,model=model,experimental=False)
    assert context is not None
    dump(ROOT/'full_prediction_inventory.json',inventories)
    return context


def contacts(a,b):
    ax=np.array([atom.coord for r in a for atom in heavy(r)]);ai=[i for i,r in enumerate(a) for atom in heavy(r)]
    bx=np.array([atom.coord for r in b for atom in heavy(r)]);bi=[j for j,r in enumerate(b) for atom in heavy(r)]
    tree=cKDTree(ax);pairs={(ai[i],bi[j]) for j,near in enumerate(tree.query_ball_point(bx,5)) for i in near}
    return sorted(pairs)


def fit(x,y):
    x,y=np.asarray(x),np.asarray(y);xc,yc=x.mean(0),y.mean(0);u,_,v=np.linalg.svd((x-xc).T@(y-yc));fix=np.eye(3);fix[-1,-1]=np.linalg.det(u@v);rot=u@fix@v;trans=yc-xc@rot
    return rot,trans,float(np.sqrt(np.mean(np.sum((x@rot+trans-y)**2,axis=1))))


def transfer(source,pep,contact_numbers,role,ctx,target_numbers):
    available=ctx['chains'][role];covered=sorted(set(contact_numbers)&set(available))
    result=dict(context=ctx['id'],contact_residues_total=len(contact_numbers),contact_residues_covered=len(covered),covered_ranges=ranges(covered),missing_ranges=ranges(set(contact_numbers)-set(available)))
    if not covered:return dict(**result,status='contact_site_missing')
    site=np.array([source[k]['CA'].coord for k in contact_numbers]);tree=cKDTree(site)
    anchors=[k for k,r in source.items() if k in available and tree.query(r['CA'].coord)[0]<=10]
    result['anchor_count']=len(anchors)
    if len(anchors)<8:return dict(**result,status='too_few_shared_anchors')
    x=np.array([source[k]['CA'].coord for k in anchors]);y=np.array([available[k]['CA'].coord for k in anchors])
    if np.linalg.svd(x-x.mean(0),compute_uv=False)[1]<1e-4:return dict(**result,status='degenerate_anchor_frame')
    rot,t,rms=fit(x,y);result['local_CA_RMSD_A']=rms
    if len(covered)!=len(contact_numbers) or rms>2:return dict(**result,status='partial_site_or_incompatible_frame')
    px=np.array([a.coord for r in pep for a in heavy(r)])@rot+t
    other_context={}
    if ctx['experimental']:
        for label,residues in [('observed_glycans',[r for r in ctx['model'].get_residues() if r.resname in ('NAG','BMA','MAN','FUC','GAL','SIA')]),
                               ('co_bound_partners',[r for ch in ctx['model'] if ch.id not in ('A','B') for r in protein(ch)])]:
            xyz=[a.coord for r in residues for a in heavy(r)]
            if xyz:
                dist=np.linalg.norm(px[:,None]-np.array(xyz)[None,:],axis=2)
                other_context[label]=dict(minimum_A=float(dist.min()),atom_pairs_lt2_A=int(np.sum(dist<2)),atom_pairs_lt1_6_A=int(np.sum(dist<1.6)))
    obstacles=[];obkeys=[]
    for other,mapping in ctx['chains'].items():
        for n,r in mapping.items():
            if other==role and n in target_numbers:continue
            for a in heavy(r):obstacles.append(a.coord);obkeys.append((other,n))
    if not obstacles:return dict(**result,status='no_additional_protein_coordinates',not_proof_of_accessibility=True)
    d=np.linalg.norm(px[:,None]-np.array(obstacles)[None,:],axis=2)
    hit=np.argwhere(d<2);severe=np.argwhere(d<1.6)
    return dict(**result,status='conditional_location_check',additional_protein_minimum_A=float(d.min()),additional_pairs_lt2_A=len(hit),additional_pairs_lt1_6_A=len(severe),other_resolved_context=other_context,
        obstructing_residues=sorted({f'{obkeys[j][0]}:{obkeys[j][1]}' for i,j in hit}),
        not_proof_of_accessibility=True,original_peptide_unrepaired=True)


def audit():
    canon={k:fasta(SEQDIR/f'{k}_precursor.fasta') for k in ('a5','b1')}
    head=read(BASE/'peptide_runs/a5b1-4WK2-ranking-20261115/inputs/input_manifest.json')['receptor_residues']
    coverage={'a5':set(),'b1':set()};head_mapping=[];head_differences=[]
    for r in head:
        if not r['polymer']:continue
        role='a5' if r['native_chain']=='A' else 'b1';n=r['native_number']+(41 if role=='a5' else 20)
        actual=seq1(r['new_name'],custom_map={'HSE':'H','HSD':'H'})
        if canon[role][n-1]!=actual:head_differences.append(dict(role=role,canonical=n,expected=canon[role][n-1],actual=actual,native_name=r['native_name'],prepared_name=r['new_name']))
        coverage[role].add(n);head_mapping.append(dict(role=role,canonical=n,author_number=r['native_number'],cns_number=r['new_number']))
    # Report deposited construct differences; never silently relabel residues as canonical.
    assert len(head_differences)<10,head_differences
    dump(ROOT/'current_head_mapping.json',dict(mapping=head_mapping,counts={r:len(s) for r,s in coverage.items()},ranges={r:ranges(s) for r,s in coverage.items()},sequence_differences=head_differences))
    print(json.dumps(dict(current_head_differences=head_differences)),flush=True)
    contexts=experimental(canon)+[full_predictions(canon)]
    histories=[];candidates=[]
    for c in read(MANIFEST)['candidates']:
        idx=c['inventory_index_not_rank'];arm=Path(c['historical_chains'][0]['original_prediction_path']).name.split('_s')[0];role=arm.split('_')[0]
        cfg=read(BASE/'peptide_runs/a5b1-20261112/runtime_configs'/f'{arm}.json');target=fasta(local(cfg['target_fasta']))
        start=canon[role].find(target)+1;assert start>0 and canon[role].count(target)==1
        end=start+len(target)-1;target_set=set(range(start,end+1));two=[]
        assert hashlib.sha256(target.encode()).hexdigest()==cfg['target_sha256']
        for h in c['historical_chains']:
            path=local(h['original_prediction_path']);assert sha(path)==h['original_prediction_sha256_at_preservation']
            model=PDBParser(QUIET=True).get_structure('old',path)[0];rec=protein(model['A']);pep=protein(model['B'])
            actual_target=''.join(aa(r) for r in rec)
            actual_start=canon[role].find(actual_target)+1
            assert actual_start>0 and canon[role].count(actual_target)==1,(idx,'historical receptor not exact canonical substring')
            actual_end=actual_start+len(rec)-1
            assert ''.join(aa(r) for r in pep)==c['sequence']
            site_pairs=contacts(rec,pep);site=sorted({actual_start+i for i,j in site_pairs})
            scores=read(local(h['original_score_path']));pae=np.asarray(scores['pae'])
            assert pae.shape==(len(rec)+15,len(rec)+15)
            p1=[float(pae[i,len(rec)+j]) for i,j in site_pairs];p2=[float(pae[len(rec)+j,i]) for i,j in site_pairs]
            originalmap={actual_start+i:r for i,r in enumerate(rec)}
            pairs=[dict(receptor_canonical=actual_start+i,peptide_position=j+1) for i,j in site_pairs]
            row=dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],arm=arm,seed=h['seed_label'],source=str(path),
                actual_receptor_start=actual_start,actual_receptor_end=actual_end,actual_receptor_length=len(rec),original_design_input_matches_actual_prediction_input=actual_target==target,
                contact_residue_count=len(site),contact_residue_ranges=ranges(site),contact_pairs=pairs,contacts_in_original_design_range=len(set(site)&target_set),
                head_contact_residues_covered=len(set(site)&coverage[role]),head_contact_residues_missing=ranges(set(site)-coverage[role]),
                peptide_mean_plddt=float(np.mean(scores['plddt'][-15:])),
                receptor_interface_mean_plddt=float(np.mean([scores['plddt'][n-actual_start] for n in site])) if site else None,
                contact_PAE_receptor_to_peptide_mean=float(np.mean(p1)) if p1 else None,
                contact_PAE_peptide_to_receptor_mean=float(np.mean(p2)) if p2 else None,
                global_iptm=scores.get('iptm'),binding_pose_validated=False,
                contexts=[transfer(originalmap,pep,site,role,ctx,set(originalmap)) for ctx in contexts])
            histories.append(row);two.append(row)
        sets=[{(p['receptor_canonical'],p['peptide_position']) for p in r['contact_pairs']} for r in two]
        residue_sets=[{p['receptor_canonical'] for p in r['contact_pairs']} for r in two]
        jac=lambda a,b:len(a&b)/len(a|b) if a|b else None
        candidates.append(dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],arm=arm,role=role,target_start=start,target_end=end,target_length=len(target),
            current_head_covered=len(target_set&coverage[role]),current_head_missing=ranges(target_set-coverage[role]),
            contact_site_Jaccard=jac(*residue_sets),contact_pair_Jaccard=jac(*sets),
            historical_sites=[dict(seed=r['seed'],actual_receptor_range=[r['actual_receptor_start'],r['actual_receptor_end']],ranges=r['contact_residue_ranges'],count=r['contact_residue_count'],head_covered=r['head_contact_residues_covered'],within_original_design=r['contacts_in_original_design_range'],peptide_plddt=r['peptide_mean_plddt']) for r in two],
            experimental_target_coverage={ctx['id']:len(target_set&set(ctx['chains'][role])) for ctx in contexts if ctx['experimental']},
            no_new_binding_rank=True))
        print(json.dumps(candidates[-1],ensure_ascii=False),flush=True)
    dump(ROOT/'historical_contact_audit.json',histories);dump(ROOT/'candidate_coverage.json',candidates)
    dump(ROOT/'summary.json',dict(candidates=candidates,new_docking_runs=0,new_MD_runs=0,new_predictions=0,method_validated=False,
        total_candidates=9,historical_structures=18,zero_original_target_coverage=[c['index'] for c in candidates if not c['current_head_covered']],
        experimental_panel_nonexhaustive=True,conditional_contexts_only=True))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['initialize','fetch','audit']);args=p.parse_args();globals()[args.action]()
