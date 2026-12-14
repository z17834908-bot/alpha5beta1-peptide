"""Verify the chemistry-reviewed receptor and export a traceable pilot bundle."""
from collections import Counter
from pathlib import Path
import json
import shutil
import numpy as np
from Bio.PDB import PDBParser,PDBIO
import a5b1_7nxd_chemistry_recheck as task
import verify_a5b1_7nxd_topology_relax as geometry

p=task.p;old=task.old;ROOT=task.ROOT


def main():
    folder=ROOT/'correction_naming'
    selection=p.read(folder/'restoration_selection.json')
    selected=set(selection['cns_residues'])
    mapping,old_alias,raw,relaxed_source=task.inputs()
    alias={tuple(r['source']):tuple(r['topology']) for r in p.read(folder/'observed_atom_aliases.json')}
    atoms=old.read_atoms(folder/'corrected.pdb')
    restored=old.read_atoms(folder/'sidechains_restored.pdb')
    relaxed=old.read_atoms(old.ROOT/'relaxation/relaxed.pdb')
    source={alias[k]:a for k,a in raw.items()}
    final_source={k:atoms[v] for k,v in alias.items()}
    aa,edges=old.signature(old.ROOT/'topology/receptor.psf')
    types={(int(r['residue_id']),r['atom_name']):r for r in aa}
    boundary=p.read(old.ROOT/'inputs/boundary_policy.json')
    fixed={alias[tuple(k)] for k in boundary['fixed_atom_keys']}
    fixed_max=max(float(np.linalg.norm(atoms[k].coord-source[k].coord)) for k in fixed)
    heavy={k for k,a in atoms.items() if a.element not in ('H','D')}
    h_only_max=max(float(np.linalg.norm(atoms[k].coord-restored[k].coord)) for k in heavy)
    restored_max=max(float(np.linalg.norm(atoms[alias[k]].coord-a.coord)) for k,a in raw.items() if k[0] in selected)
    unselected_max=max(float(np.linalg.norm(final_source[k].coord-a.coord)) for k,a in relaxed_source.items() if k[0] not in selected)
    moves=[dict(source_atom=k,topology_atom=alias[k],displacement_A=float(np.linalg.norm(final_source[k].coord-a.coord))) for k,a in raw.items()]
    # Check the explicit symmetric permutation, including attached H groups.
    symmetry=[]
    for row in selection['ARG_symmetric_name_normalization']:
        n=row['cns_number']
        pairs=[('NH1','NH2'),('HH11','HH21'),('HH12','HH22')]
        equal=all(types[n,a]['chemical_type']==types[n,b]['chemical_type'] and types[n,a]['charge']==types[n,b]['charge'] for a,b in pairs)
        symmetry.append(dict(**row,equal_types_and_charges=equal,final_improper_deg=task.dihedral(atoms,n,('CD','NE','CZ','NH1'))))
    covalent=[];metal=[]
    for c in p.read(old.ROOT/'inputs/connections.json'):
        ends=[alias[tuple(k)] for k in c['ends']]
        distance=float(np.linalg.norm(atoms[ends[0]].coord-atoms[ends[1]].coord))
        old_ends=[old_alias[tuple(k)] for k in c['ends']]
        old_distance=float(np.linalg.norm(relaxed[old_ends[0]].coord-relaxed[old_ends[1]].coord))
        row=dict(**c,final_A=distance,change_from_relaxed_A=abs(distance-old_distance))
        (metal if c['type']=='metalc' else covalent).append(row)
    peptide=[]
    for r in p.read(old.prep.ROOT/'peptide_connectivity.json'):
        offset=1000 if r['chain']=='B' else 0
        d=float(np.linalg.norm(atoms[r['left']+offset,'C'].coord-atoms[r['right']+offset,'N'].coord))
        peptide.append(dict(**r,final_CN_A=d,passed=1.15<=d<=1.55))
    stereo=[]
    for r in p.read(old.ROOT/'stereochemistry.json'):
        v=geometry.signed_volume(atoms,tuple(r['atom']),[tuple(k) for k in r['neighbors']])
        stereo.append(dict(atom=r['atom'],source_volume=r['initial_volume'],final_volume=v,sign_preserved=v*r['initial_volume']>0))
    overlap=geometry.overlaps(atoms,edges)
    raw_overlap=geometry.overlaps(source,edges)
    bv=p.read(ROOT/'independent_validation/before.json');fv=p.read(ROOT/'independent_validation/final.json')
    bi=task.validation_index(bv);fi=task.validation_index(fv)
    new=task.newly_outlying(bi,fi)
    br=task.validation_index(bv,'ramachandran');fr=task.validation_index(fv,'ramachandran')
    assert set(br)==set(fr)
    transitions=Counter(bi[k]['evaluation']+' -> '+fi[k]['evaluation'] for k in bi)
    mapped={(r['output_chain'],r['canonical']):r for r in mapping if r['polymer']}
    quality=[]
    for kind,idx in [('rotamer',fi),('ramachandran',fr)]:
        for k,r in idx.items():
            if r['outlier']:quality.append(dict(kind=kind,residue=mapped[k[:2]],validation=r))
    exclusions={n:['fragment_boundary_8A'] for n in boundary['excluded_cns_residues']}
    for r in quality:exclusions.setdefault(r['residue']['cns_number'],[]).append(r['kind']+'_outlier')
    frozen=p.read(ROOT/'frozen_sources.json')
    changed=[f for f,h in frozen.items() if not Path(f).is_file() or p.sha(Path(f))!=h]
    parameter_changes=[f for f,h in p.read(old.ROOT/'parameter_provenance.json').items() if p.sha(Path(f))!=h]
    graph=p.read(ROOT/'intr_residue_bond_check.json')
    name_permutation={old_alias[k]:alias[k] for k in alias}
    heavy_edges={e for e in edges if all(k in name_permutation for k in e)}
    permuted_edges={tuple(sorted(name_permutation[k] for k in e)) for e in heavy_edges}
    checks=dict(frozen_sources_unchanged=not changed,forcefield_files_unchanged=not parameter_changes,
        original_psf_retained=True,all_atoms_retained=set(atoms)==set(relaxed),observed_heavy_atom_bijection=heavy==set(alias.values()) and len(alias)==len(set(alias.values())),
        CCD_intra_residue_heavy_bonds_match=graph['passed'] and heavy_edges==permuted_edges,fixed_heavy_atoms_preserved=fixed_max==0,
        H_only_correction_keeps_heavy_atoms=h_only_max==0,selected_sidechains_physically_restored=restored_max==0,
        unselected_heavy_atoms_unchanged=unselected_max==0,ARG_permutation_same_type_charge=all(r['equal_types_and_charges'] for r in symmetry),
        ARG_naming_matches_parameter=all(task.angular_difference(r['final_improper_deg'],0)<5 for r in symmetry),
        all_crosslinks_and_metals_unchanged_from_relaxed=all(r['change_from_relaxed_A']==0 for r in covalent+metal),
        peptide_geometry=all(r['passed'] for r in peptide),chirality_signs_preserved=all(r['sign_preserved'] for r in stereo),
        no_new_rotamer_outliers=not new,ramachandran_classifications_unchanged=all(br[k]['rama_type']==fr[k]['rama_type'] and br[k]['outlier']==fr[k]['outlier'] for k in br),
        heavy_overlap_count_below_source=len(overlap)<=len(raw_overlap))
    summary=dict(checks=checks,review_checks_passed=all(checks.values()),frozen_file_count=len(frozen),changed_originals=changed,
        restored_protein_sidechains=len(selected),ARG_symmetric_permutations=len(symmetry),
        protein_rotamer_summaries={label:p.read(ROOT/'independent_validation'/f'{name}.json')['rotamers']['summary_results'][''] for label,name in [('source','before'),('first_relaxation','after'),('reviewed','final')]},
        ramachandran_summary=fv['ramachandran']['summary_results'][''],rotamer_transitions=dict(transitions),new_rotamer_outliers=new,
        heavy_overlap_source=len(raw_overlap),heavy_overlap_first_relaxation=len(p.read(old.ROOT/'heavy_overlaps_after.json')),heavy_overlap_reviewed=len(overlap),
        fixed_heavy_max_displacement_A=fixed_max,observed_heavy_max_displacement_A=max(r['displacement_A'] for r in moves),
        observed_heavy_RMS_displacement_A=float(np.sqrt(np.mean([r['displacement_A']**2 for r in moves]))),
        chirality_checked=len(stereo),peptide_bonds_checked=len(peptide),atom_count=len(atoms),observed_heavy_atoms=len(heavy),
        boundary_excluded_residues=len(boundary['excluded_cns_residues']),combined_site_excluded_residues=len(exclusions),
        original_displacement_gate_status='unchanged: failed; this review diagnoses chemistry and names rather than changing that gate',
        status='chemistry_reviewed_receptor_for_method_pilot',method_validated=False,new_docking_runs=0,
        overlap_metric='Bondi heavy-atom overlap >0.4 A; bonded and 1-3 pairs and metals excluded; not MolProbity clashscore')
    for name,obj in [('summary',summary),('final_atom_displacements',moves),('final_covalent_geometry',covalent),('final_metal_geometry',metal),('final_peptide_geometry',peptide),('final_stereochemistry',stereo),('final_heavy_overlaps',overlap),('ARG_symmetry_verification',symmetry),('quality_annotations',quality)]:p.dump(ROOT/(name+'.json'),obj)
    assert all(checks.values()),checks
    bundle=ROOT/'bundle'
    shutil.copyfile(old.ROOT/'topology/receptor.psf',bundle/'receptor_7NXD.psf')
    checks['original_psf_retained']=p.sha(bundle/'receptor_7NXD.psf')==p.sha(old.ROOT/'topology/receptor.psf')
    assert checks['original_psf_retained']
    inv={v:k for k,v in alias.items()};lines=[]
    for line in (folder/'corrected.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            k=(int(line[22:26]),line[12:16].strip())
            if k in inv:
                a=raw[inv[k]];line=line[:54]+f'{a.occupancy:6.2f}{a.bfactor:6.2f}'+line[66:]
            lines.append(line)
    (bundle/'receptor_7NXD_reviewed_cns.pdb').write_text('REMARK 900 CHEMISTRY-REVIEWED RECEPTOR FOR METHOD PILOT\nREMARK 900 ARG SYMMETRIC NAME MAPPING IN observed_atom_aliases.json\nREMARK 900 HEAVY OCCUPANCY/B FACTOR INHERITED; H ARE MODELED\n'+'\n'.join(lines)+'\nEND\n')
    model=PDBParser(QUIET=True).get_structure('7NXD',old.prep.ROOT/'receptor/7NXD_observed_segmented.pdb')
    lookup={(r['output_chain'],r['output_number']):r for r in mapping}
    for a in model.get_atoms():
        m=lookup[a.parent.parent.id,a.parent.id[1]]
        key=(m['cns_number'],m['atom_renames'].get(a.name,a.name))
        a.coord=final_source[key].coord.copy()
    io=PDBIO();io.set_structure(model);io.save(str(bundle/'receptor_7NXD_reviewed_heavy.pdb'))
    assert len(list(model.get_atoms()))==12805
    exported=old.read_atoms(bundle/'receptor_7NXD_reviewed_cns.pdb')
    checks['CNS_export_matches_verified_coordinates']=set(exported)==set(atoms) and all(np.array_equal(a.coord,atoms[k].coord) for k,a in exported.items())
    pdb_keys=[(int(line[22:26]),line[12:16].strip()) for line in (bundle/'receptor_7NXD_reviewed_cns.pdb').read_text().splitlines() if line.startswith(('ATOM  ','HETATM'))]
    checks['CNS_PDB_atom_order_matches_PSF']=pdb_keys==[(int(r['residue_id']),r['atom_name']) for r in aa]
    heavy_export=PDBParser(QUIET=True).get_structure('export',bundle/'receptor_7NXD_reviewed_heavy.pdb')
    exported_difference=[]
    for a in heavy_export.get_atoms():
        m=lookup[a.parent.parent.id,a.parent.id[1]]
        key=(m['cns_number'],m['atom_renames'].get(a.name,a.name))
        exported_difference.append(float(np.linalg.norm(a.coord-final_source[key].coord)))
    checks['segmented_heavy_export_matches_verified_coordinates']=len(exported_difference)==12805 and max(exported_difference)==0
    assert all(checks.values()),checks
    p.dump(ROOT/'summary.json',summary)
    for src,dest in [(old.ROOT/'inputs/residue_mapping.json','residue_mapping.json'),(folder/'observed_atom_aliases.json','observed_atom_aliases.json'),(old.ROOT/'inputs/boundary_policy.json','boundary_exclusions.json'),(ROOT/'quality_annotations.json','quality_annotations.json')]:shutil.copyfile(src,bundle/dest)
    p.dump(bundle/'site_exclusions.json',dict(excluded_cns_residues=sorted(exclusions),reasons=exclusions,
        policy='Do not use these residues as new docking restraint endpoints. Inspect neighboring geometry when defining any pilot site. This does not model missing loop or membrane volume.'))
    p.dump(bundle/'use_policy.json',dict(status=summary['status'],intended_use='Receptor-side method development and a bounded docking pilot with controls, using the bundled exclusions and mapping.',
        validation='Top8000 rotamer and Ramachandran review, CCD chemistry and coordinate/connectivity checks; no post-repair experimental density fit or complete MolProbity clashscore.',
        residual_quality='11 pre-existing rotamer outliers and one pre-existing Ramachandran outlier are annotated and excluded as restraint endpoints.',
        gaps='Observed six segments retained; missing loops, full glycan extensions and membrane unmodeled. Neutral fragment ends are not complete MD caps.',
        candidate_ranking='Not changed by this receptor work. Docking method controls remain to be tested.',method_validated=False,explicit_solvent_MD_ready=False))
    write_report(summary,selection)
    scripts=[Path(task.__file__),Path(__file__),p.REPO/'scripts/a5b1_cctbx_validate.py',p.REPO/'scripts/setup_a5b1_validation_data.py',p.REPO/'tests/test_a5b1_7nxd_chemistry_recheck.py']
    verification=dict(checks=checks,scripts={str(f):p.sha(f) for f in scripts},outputs={str(f):p.sha(f) for f in ROOT.rglob('*') if f.is_file() and f.name!='final_verification.json'})
    p.dump(ROOT/'final_verification.json',verification)
    p.dump(p.REPO/'docs'/f'{task.STEM}_summary.json',summary)
    p.dump(p.REPO/'docs'/f'{task.STEM}_verification.json',verification)
    shutil.copyfile(ROOT/'review_scope.json',p.REPO/'config'/f'{task.STEM}_scope.json')
    print(json.dumps(summary,ensure_ascii=False),flush=True)


def write_report(s,selection):
    amides=p.read(ROOT/'all_30_NAG_amides.json')
    rot=s['protein_rotamer_summaries'];local=str(ROOT).replace('/mnt/e/','E:/')
    names={r['cns_number']:r for r in p.read(old.ROOT/'inputs/residue_mapping.json')}
    rows=['# 7NXD受体化学复核与可复用文件包','',
        '日期：2026-11-19。已完成全蛋白独立侧链检查、糖酰胺检查、二硫键对照和定点修正，导出用于对接方法小规模测试的受体文件包。',
        '此次复核发现：前一轮的位移超限混合了有益的糖/二硫键修复，以及由精氨酸对称原子命名不兼容引发的真实侧链变形。仅以位移或总能量决定保留模型不够。旧档案与旧失败门槛均保留。','',
        '## 关键修正','',
        '对全部1362个可评估侧链使用独立CCTBX 2025.11 rotalyze和官方Top8000参考数据；其余ALA/GLY等不进入该侧链统计。原结构15个异常，初次修整后35个，其中24个为新增、4个原异常改善。R541由Favored变为OUTLIER，不能只归因于正常调整。',
        '恢复24个新增异常侧链时，CNS improper能量仍为45854.5。追查本机力场发现：ARG的CD–NE–CZ–NH1 improper目标为0°，原结构16个ARG使用约180°的等价末端氮命名。NH1/NH2及各自氢具有相同类型和电荷；若不先处理对称对应，最小化会用坐标变形去满足命名约定。',
        '最终恢复31个侧链：24个新增异常位点，加上尚未包含的7个命名不兼容ARG。16个ARG交换NH1/NH2及其附属氢的对应关系，物理重原子位置保留原结构；映射逐原子保存。PSF和参数不改。其余糖、二硫键和受约束修整保留；只再优化氢，全部重原子固定。',
        '修正后improper能量降至1453.48；这是命名兼容性的辅助诊断，不是亲和力或实验结构真实性评分。首次恢复但未处理命名的中间结果保存在correction，最终版本在correction_naming。','',
        '| 指标 | 原结构 | 初次局部修整 | 本轮复核版本 |','|---|---:|---:|---:|',
        f"| 侧链异常 / 1362 | {rot['source']['num_outliers']} | {rot['first_relaxation']['num_outliers']} | {rot['reviewed']['num_outliers']} |",
        f"| Favored侧链 / 1362 | {rot['source']['num_favored']} | {rot['first_relaxation']['num_favored']} | {rot['reviewed']['num_favored']} |",
        '| Ramachandran异常 / 1583 | 1 | 1 | 1 |',
        f"| 重原子重叠对数 | {s['heavy_overlap_source']} | {s['heavy_overlap_first_relaxation']} | {s['heavy_overlap_reviewed']} |",'',
        '最终没有新增侧链异常；残余11个均已存在于原结构。Favored总数没有超过原结构，不能称所有侧链都得到改善。重叠对数采用Bondi半径重叠>0.4 Å，排除共价及1–3对与金属，并非MolProbity clashscore；不同指标存在取舍。','',
        '## 保留的糖和二硫键修复','',
        f"30个NAG的C2–N2–C7–C8相对CCD理想反式角度偏差，中位数从{np.median([r['before']['trans_deviation_deg'] for r in amides]):.2f}°降到{np.median([r['after']['trans_deviation_deg'] for r in amides]):.2f}°；最大最终偏差{max(r['after']['trans_deviation_deg'] for r in amides):.2f}°。全部11462条残基内重原子键匹配CCD，无缺失或额外键。12个NAG原子虽移动超过旧1.5 Å门槛，但该变化具有化学依据；这并不证明其局部构象已得到密度支持。",
        'β1 C401–C415的S–S距离由2.303 Å变为2.048 Å；7NWL为2.031 Å，9P6S为2.027 Å，力场目标2.030 Å。7NWL与7NXD来自同一研究，不能当作完全独立重复；9P6S提供额外结构参照。全部37条二硫键、40条糖共价连接和41条金属配位都从初次修整版本完整保留。','',
        '## 完整性检查与剩余适用范围','',
        f"{len(s['checks'])}项本轮检查全部通过；{s['frozen_file_count']}份冻结文件哈希未变。保留17485个拓扑原子，其中12805个原有重原子；1589条肽键几何通过，1796个手性中心未翻转。固定重原子及金属的位移为0；所有非恢复残基的重原子与前一版本一致。导出PDB的坐标、原子次序及与PSF的一致性也重新读取检查。9项相关算法测试通过，其中3项为本轮新增。",
        f"边界排除区仍为89个残基，加上残余几何异常位点后，共{s['combined_site_excluded_residues']}个残基不用于新的对接约束端点。选择位点时还要检查邻近几何。没有补造缺失环、膜或糖链延伸，也未重建完整MD封端。",
        '该文件包可进入带对照的小规模对接方法测试。后续应固定受体版本与位点，先检验阳性参照、无关/打乱序列对照及重复运行，再用同一流程评价候选。本轮没有运行新对接，没有更新9条候选排序，也没有新增结合或Gal-3功能结论。','',
        '## 文件使用','',
        f'- `{local}/bundle/receptor_7NXD_reviewed_cns.pdb`：含氢、CNS编号，与同目录PSF配套。',
        '- `receptor_7NXD_reviewed_heavy.pdb`：六段蛋白及异源原子的可视化/比对副本，保留原分段和原子命名；不要直接与CNS编号PSF混用。',
        '- `residue_mapping.json`与`observed_atom_aliases.json`：标准编号、分段编号、CNS编号及16个ARG对称原子映射。',
        '- `site_exclusions.json`、`quality_annotations.json`、`use_policy.json`：位点排除、残余异常和使用范围。',
        '- `independent_validation`：原始、初次修整、中间修正、最终四份独立验证及参考数据哈希；`final_verification.json`记录脚本与产物校验。','',
        '31个恢复侧链（标准UniProt编号）：'+', '.join(('α5' if names[n]['source_chain']=='A' else 'β1')+' '+names[n]['name']+str(names[n]['canonical']) for n in selection['cns_residues'])+'。','',
        '## 来源与复现','',
        '实验坐标、CCD、原wwPDB验证和本机力场均沿用此前归档；独立验证用新隔离环境，不修改HADDOCK环境。参考数据下载时的URL、SHA256与日期见reference_data_receipts.json。',
        '[RCSB NAG CCD](https://www.rcsb.org/ligand/NAG)、[7NWL](https://www.rcsb.org/structure/7NWL)、[9P6S](https://www.rcsb.org/structure/9P6S)、[CCTBX validation](https://cctbx.github.io/mmtbx/mmtbx.validation.html)、[Top8000官方参考数据](https://github.com/rlabduke/reference_data)、[CCP4 monomer库](https://github.com/MonomerLibrary/monomers)。',
        '脚本顺序：setup_a5b1_validation_data.py download/cache；a5b1_7nxd_chemistry_recheck.py export/chemistry；a5b1_cctbx_validate.py分别验证before与after；compare、repair、中间验证、normalize_repair、最终验证；verify_a5b1_7nxd_chemistry_recheck.py。修改坐标的操作拒绝覆盖已有目录。',
        '分支：codex/a5b1-7nxd-chemistry-recheck-20261119。本轮只提交相关代码、测试及报告，未合并、未推送。']
    report='\n'.join(rows)+'\n'
    (ROOT/'README.md').write_text(report,encoding='utf-8')
    (ROOT/'bundle/README.md').write_text(report,encoding='utf-8')
    (p.REPO/'docs'/f'{task.STEM}_report.md').write_text(report,encoding='utf-8')


if __name__=='__main__':main()
