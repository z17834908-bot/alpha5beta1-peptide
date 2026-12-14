"""Chemical recheck of the 7NXD repair, with independent protein validation."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import shutil
import gzip
import os
import re
import subprocess
import time
import numpy as np
from Bio.PDB import PDBIO, MMCIFParser
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.vectors import Vector, calc_dihedral
import a5b1_7nxd_topology_relax as old

p=old.p
ROOT=p.BASE/'peptide_runs/a5b1-7nxd-chemistry-recheck-20261119'
STEM='a5b1_7nxd_chemistry_recheck_20261119'


def angular_difference(a,b):
    return abs((a-b+180)%360-180)


def dihedral(atoms,number,names):
    return float(np.degrees(calc_dihedral(*[Vector(atoms[number,n].coord) for n in names])))


def planarity(xyz):
    xyz=np.asarray(xyz)
    return float(np.linalg.svd(xyz-xyz.mean(0),compute_uv=False)[-1]/np.sqrt(len(xyz)))


def validation_index(data,kind='rotamers'):
    return {(r['chain_id'],int(r['resseq']),r['icode'].strip(),r['altloc'].strip()):r
            for r in data[kind]['flat_results']}


def newly_outlying(before,after):
    assert set(before)==set(after),'Validation residue coverage changed'
    return [k for k in sorted(before) if after[k]['outlier'] and not before[k]['outlier']]


def compare():
    folder=ROOT/'independent_validation'
    before=p.read(folder/'before.json');after=p.read(folder/'after.json')
    bi=validation_index(before);ai=validation_index(after)
    mapping=p.read(old.ROOT/'inputs/residue_mapping.json')
    mapped={(r['output_chain'],r['canonical']):r for r in mapping if r['polymer']}
    new=newly_outlying(bi,ai)
    rows=[dict(key=k,residue=mapped[k[:2]],before=bi[k],after=ai[k]) for k in new]
    result=dict(summaries={label:{kind:data[kind]['summary_results'] for kind in ('rotamers','ramachandran')}
                          for label,data in [('before',before),('after',after)]},
                newly_outlying=rows,resolved_outliers=[k for k in sorted(bi) if bi[k]['outlier'] and not ai[k]['outlier']],
                coverage=len(bi),ARG541=dict(before=bi[('D',541,'','')],after=ai[('D',541,'','')]))
    p.dump(ROOT/'protein_comparison.json',result)
    print(json.dumps(dict(summaries=result['summaries'],new_outliers=[(r['key'],r['residue']['name']) for r in rows],resolved_count=len(result['resolved_outliers']),ARG541=result['ARG541'])),flush=True)


def repair(normalize=False):
    comparison=p.read(ROOT/'protein_comparison.json')
    selected=sorted(r['residue']['cns_number'] for r in comparison['newly_outlying'])
    mapping,alias,before,_=inputs()
    swapped=[]
    if normalize:
        for m in mapping:
            if m['name']=='ARG':
                phi=dihedral(before,m['cns_number'],('CD','NE','CZ','NH1'))
                if angular_difference(phi,0)>90:
                    assert angular_difference(phi,180)<5
                    swapped.append(dict(cns_number=m['cns_number'],source_improper_deg=phi))
        selected=sorted(set(selected)|{r['cns_number'] for r in swapped})
        for r in swapped:
            n=r['cns_number'];alias[n,'NH1']=(n,'NH2');alias[n,'NH2']=(n,'NH1')
    # Restoring a crosslinked sidechain requires a different, explicitly reviewed repair.
    links=p.read(old.ROOT/'inputs/connections.json')
    assert not [c for c in links if any(k[0] in selected for k in c['ends'])]
    folder=ROOT/('correction_naming' if normalize else 'correction');folder.mkdir(exist_ok=False)
    work=Path('/mnt/e/peptide_scratch/a5b1_7nxd_chemistry_recheck_20261119'+('_naming' if normalize else ''));work.mkdir(exist_ok=False)
    p.dump(folder/'restoration_selection.json',dict(cns_residues=selected,
        reason='All newly introduced Top8000 rotamer outliers, plus all source ARG residues with symmetry-equivalent terminal N names opposite to the CNS convention when normalization is enabled. No peptide scores used.',
        source=str(old.ROOT/'relaxation/h_completed.pdb'),heavy_policy='Restore selected protein sidechain heavy atoms to experimental coordinates. All heavy atoms fixed during H-only relaxation.',
        hydrogen_policy='Initialize selected residue H from the source-coordinate H-completed model; then minimize all H only, 500 steps maximum.',
        declared_connection_endpoints_in_selection=0,ARG_symmetric_name_normalization=swapped))
    p.dump(folder/'observed_atom_aliases.json',[dict(source=list(k),topology=list(v)) for k,v in alias.items()])
    source=old.read_atoms(old.ROOT/'relaxation/h_completed.pdb')
    swap_ids={r['cns_number'] for r in swapped}
    symmetric_names={'NH1':'NH2','NH2':'NH1','HH11':'HH21','HH12':'HH22','HH21':'HH11','HH22':'HH12'}
    aa,_=old.signature(old.ROOT/'topology/receptor.psf')
    aa={(int(r['residue_id']),r['atom_name']):r for r in aa}
    for n in swap_ids:
        # This is a name permutation between equal-type/equal-charge sites.
        for name,partner in symmetric_names.items():
            if (n,name) in aa:
                assert aa[n,name]['charge']==aa[n,partner]['charge']
                assert aa[n,name]['chemical_type']==aa[n,partner]['chemical_type']
    lines=[];restored=[]
    for line in (old.ROOT/'relaxation/relaxed.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            k=(int(line[22:26]),line[12:16].strip())
            if k[0] in selected and k[1] not in ('N','CA','C','O','OXT'):
                sk=(k[0],symmetric_names.get(k[1],k[1])) if k[0] in swap_ids else k
                line=line[:30]+''.join(f'{v:8.3f}' for v in source[sk].coord)+line[54:]
                restored.append(k)
            lines.append(line)
    (folder/'sidechains_restored.pdb').write_text('\n'.join(lines)+'\nEND\n')
    p.dump(folder/'restored_atom_keys.json',restored)
    shutil.copyfile(folder/'sidechains_restored.pdb',work/'input.pdb')
    shutil.copyfile(old.ROOT/'topology/receptor.psf',work/'receptor.psf')
    code='structure @@receptor.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\ncoor @@input.pdb\n'
    code+='fix select=(not hydrogen) end\nflags exclude * include bond angl dihe impr vdw end\nenergy end\n'
    code+='display CORRECTION_BEFORE $ener $bond $angl $dihe $impr $vdw\nminimize powell nstep=500 drop=0.01 end\nenergy end\n'
    code+='display CORRECTION_AFTER $ener $bond $angl $dihe $impr $vdw\nwrite coor output=corrected.pdb end\nstop\n'
    (folder/'hydrogen_only.inp').write_text(code)
    env=dict(os.environ,TOPPAR=str(old.PKG/'cns/toppar'),MODULE=str(old.PKG/'modules/refinement/emref/cns'),MODDIR='.',OMP_NUM_THREADS='1')
    start=time.monotonic()
    run=subprocess.run([str(old.cns_exec)],input=code,text=True,capture_output=True,cwd=work,env=env,timeout=900)
    (folder/'hydrogen_only.out.gz').write_bytes(gzip.compress(run.stdout.encode()))
    (folder/'hydrogen_only.stderr').write_text(run.stderr)
    p.dump(folder/'execution.json',dict(returncode=run.returncode,seconds=time.monotonic()-start))
    assert run.returncode==0 and 'Program stopped at:' in run.stdout and not re.search(r'%\S+-(?:ERR|ERROR)',run.stdout)
    shutil.copyfile(work/'corrected.pdb',folder/'corrected.pdb')
    energies={m[1]:[float(v) for v in m[2].split()] for m in re.finditer(r'^CORRECTION_(\w+)\s+([^\n]+)$',run.stdout,re.M)}
    p.dump(folder/'energies.json',dict(columns=['total','bond','angle','dihedral','improper','vdw'],values=energies))
    atoms=old.read_atoms(folder/'corrected.pdb')
    write_validation_pdb({k:atoms[v] for k,v in alias.items()},ROOT/('independent_validation/final.pdb' if normalize else 'independent_validation/corrected.pdb'),mapping)
    print(json.dumps(dict(restored_residues=len(selected),restored_atoms_including_H=len(restored),energies=energies)),flush=True)


def normalize_repair():
    repair(normalize=True)


def inputs():
    mapping=p.read(old.ROOT/'inputs/residue_mapping.json')
    alias={tuple(r['source']):tuple(r['topology']) for r in p.read(old.ROOT/'topology/observed_atom_aliases.json')}
    before=old.read_atoms(old.ROOT/'inputs/receptor.pdb')
    after=old.read_atoms(old.ROOT/'relaxation/relaxed.pdb')
    return mapping,alias,before,{k:after[v] for k,v in alias.items()}


def write_validation_pdb(atoms,path,mapping):
    model=Model(0)
    for m in mapping:
        if not m['polymer']:
            continue
        cid=m['output_chain']
        if cid not in model:
            model.add(Chain(cid))
        res=Residue((' ',m['canonical'],' '),m['name'],' ')
        for (n,name),a in atoms.items():
            if n==m['cns_number']:
                new=a.copy();new.id=new.name=name;new.fullname=f' {name:<3}' if len(name)<4 else name;new.segid=cid
                res.add(new)
        model[cid].add(res)
    io=PDBIO();io.set_structure(model);io.save(str(path))


def export():
    mapping,alias,before,after=inputs()
    write_validation_pdb(before,ROOT/'independent_validation/before.pdb',mapping)
    write_validation_pdb(after,ROOT/'independent_validation/after.pdb',mapping)
    print('Protein-only validation copies exported; canonical numbering in six observed segments.',flush=True)


def chemistry():
    mapping,alias,before,after=inputs()
    _,bonds=old.signature(old.ROOT/'topology/receptor.psf')
    expected=set();ccd_cache={}
    for m in mapping:
        name=m['name']
        if name not in ccd_cache:
            ccd_cache[name]=p.MMCIF2Dict(old.prep.ROOT/'sources'/f'CCD_{name}.cif')
        for row in old.prep.rows(ccd_cache[name],'_chem_comp_bond'):
            a=(m['cns_number'],row['atom_id_1']);b=(m['cns_number'],row['atom_id_2'])
            if a in alias and b in alias:
                expected.add(tuple(sorted((alias[a],alias[b]))))
    observed=set(alias.values())
    actual={edge for edge in bonds if edge[0] in observed and edge[1] in observed and edge[0][0]==edge[1][0]}
    graph=dict(expected=len(expected),actual=len(actual),missing=sorted(expected-actual),extra=sorted(actual-expected),passed=expected==actual)
    p.dump(ROOT/'intr_residue_bond_check.json',graph)
    ccd=ccd_cache['NAG']
    ideal={r['atom_id']:np.array([float(r['pdbx_model_Cartn_'+c+'_ideal']) for c in ('x','y','z')]) for r in old.prep.rows(ccd,'_chem_comp_atom')}
    names=('C2','N2','C7','C8')
    ideal_torsion=float(np.degrees(calc_dihedral(*[Vector(ideal[k]) for k in names])))
    amides=[]
    for m in mapping:
        if m['name']!='NAG':
            continue
        number=m['cns_number'];result=dict(residue=m,CCD_ideal_trans_deg=ideal_torsion)
        for label,atoms in [('before',before),('after',after)]:
            tors=dihedral(atoms,number,names)
            plane=planarity([atoms[number,k].coord for k in ('C2','N2','C7','O7','C8')])
            deviations=[]
            for row in old.prep.rows(ccd,'_chem_comp_bond'):
                a,b=row['atom_id_1'],row['atom_id_2']
                if (number,a) in atoms and (number,b) in atoms:
                    deviations.append(float(np.linalg.norm(atoms[number,a].coord-atoms[number,b].coord)-np.linalg.norm(ideal[a]-ideal[b])))
            result[label]=dict(amide_dihedral_deg=tors,trans_deviation_deg=angular_difference(tors,ideal_torsion),amide_plane_RMS_A=plane,
                               bond_length_RMS_difference_from_CCD_ideal_A=float(np.sqrt(np.mean(np.array(deviations)**2))))
        amides.append(result)
    p.dump(ROOT/'all_30_NAG_amides.json',amides)
    source_refs=[]
    for pid in ('7NXD','7NWL','9P6S'):
        file=p.ROOT/'sources'/f'{pid}.cif';raw=p.MMCIF2Dict(file)
        ref=next(r for r in old.prep.rows(raw,'_struct_ref_seq') if r['pdbx_strand_id']=='B' and r['pdbx_db_accession']=='P05556')
        offset=int(ref['db_align_beg'])-int(ref['pdbx_auth_seq_align_beg'])
        model=MMCIFParser(QUIET=True).get_structure(pid,file)[0]
        a,b=model['B'][401-offset],model['B'][415-offset]
        assert a.resname==b.resname=='CYS'
        source_refs.append(dict(pdb=pid,source_sha256=p.sha(file),SS_distance_A=float(np.linalg.norm(a['SG'].coord-b['SG'].coord))))
    p.dump(ROOT/'disulfide_comparison.json',dict(experimental_references=source_refs,relaxed_distance_A=float(np.linalg.norm(after[1401,'SG'].coord-after[1415,'SG'].coord)),
        comparison='7NWL and 7NXD are related structures from the same study; 9P6S is an additional structure. Conformational context differs.'))
    arg={}
    for label,atoms in [('before',before),('after',after)]:
        arg[label]=dict(chi_deg=[dihedral(atoms,1541,ns) for ns in [('N','CA','CB','CG'),('CA','CB','CG','CD'),('CB','CG','CD','NE'),('CG','CD','NE','CZ')]],
                        guanidinium_plane_RMS_A=planarity([atoms[1541,k].coord for k in ('CD','NE','CZ','NH1','NH2')]))
    arg['original_wwPDB_annotation']=[r for r in p.read(old.prep.ROOT/'wwpdb_validation_residues.json') if r['attributes'].get('chain')=='B' and r['attributes'].get('resnum')=='521']
    p.dump(ROOT/'ARG541_review.json',arg)
    print(json.dumps(dict(graph=graph,NAG_count=len(amides),NAG_before_trans_deviation_median=float(np.median([r['before']['trans_deviation_deg'] for r in amides])),
        NAG_after_trans_deviation_median=float(np.median([r['after']['trans_deviation_deg'] for r in amides])),NAG_after_trans_deviation_max=max(r['after']['trans_deviation_deg'] for r in amides))),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['export','chemistry','compare','repair','normalize_repair'])
    globals()[parser.parse_args().action]()
