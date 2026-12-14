"""Evaluate all predeclared receptor-geometry criteria, retaining failures."""
from collections import defaultdict
from pathlib import Path
import json
import shutil
import numpy as np
from scipy.spatial import cKDTree
import a5b1_7nxd_topology_relax as task

p=task.p
ROOT=task.ROOT


def excluded_pairs(edges):
    neighbors=defaultdict(set)
    for a,b in edges:
        neighbors[a].add(b);neighbors[b].add(a)
    out=set(edges)
    for a,nb in list(neighbors.items()):
        for b in nb:
            out.update(tuple(sorted((a,c))) for c in neighbors[b] if a!=c)
    return out,neighbors


def overlaps(atoms,edges):
    excluded,_=excluded_pairs(edges)
    radii={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80}
    keys=sorted(k for k,a in atoms.items() if a.element in radii)
    xyz=np.asarray([atoms[k].coord for k in keys])
    out=[]
    for i,j in sorted(cKDTree(xyz).query_pairs(3.6)):
        a,b=keys[i],keys[j]
        if tuple(sorted((a,b))) in excluded:
            continue
        distance=float(np.linalg.norm(xyz[i]-xyz[j]))
        overlap=radii[atoms[a].element]+radii[atoms[b].element]-distance
        if overlap>.4:
            out.append(dict(atom1=a,atom2=b,distance_A=distance,overlap_A=overlap))
    return out


def signed_volume(atoms,center,neighbors):
    return float(np.linalg.det([atoms[k].coord-atoms[center].coord for k in neighbors]))


def main():
    protocol=p.read(ROOT/'protocol.json')
    gate=protocol['gate']
    topology=p.read(ROOT/'topology/topology_verification.json')
    aa,edges=task.signature(ROOT/'topology/receptor.psf')
    before=task.read_atoms(ROOT/'relaxation/h_completed.pdb')
    after=task.read_atoms(ROOT/'relaxation/relaxed.pdb')
    raw=task.read_atoms(ROOT/'inputs/receptor.pdb')
    alias={tuple(r['source']):tuple(r['topology']) for r in p.read(ROOT/'topology/observed_atom_aliases.json')}
    boundary=p.read(ROOT/'inputs/boundary_policy.json')
    fixed={alias[tuple(k)] for k in boundary['fixed_atom_keys']}
    assert set(before)==set(after)
    source_in_topology={v:raw[k] for k,v in alias.items()}
    moves=[dict(atom=k,displacement_A=float(np.linalg.norm(after[k].coord-a.coord)),fixed=k in fixed) for k,a in source_in_topology.items()]
    fixed_max=max(r['displacement_A'] for r in moves if r['fixed'])
    heavy_max=max(r['displacement_A'] for r in moves)
    completion_max=max(float(np.linalg.norm(before[k].coord-a.coord)) for k,a in source_in_topology.items())
    covalent=[];metal=[]
    for c in p.read(ROOT/'inputs/connections.json'):
        left,right=(alias[tuple(k)] for k in c['ends'])
        initial=float(np.linalg.norm(raw[tuple(c['ends'][0])].coord-raw[tuple(c['ends'][1])].coord))
        final=float(np.linalg.norm(after[left].coord-after[right].coord))
        row=dict(**c,initial_A=initial,final_A=final,change_A=abs(final-initial))
        (metal if c['type']=='metalc' else covalent).append(row)
    peptide=[]
    for b in p.read(task.prep.ROOT/'peptide_connectivity.json'):
        offset=1000 if b['chain']=='B' else 0
        distance=float(np.linalg.norm(after[b['left']+offset,'C'].coord-after[b['right']+offset,'N'].coord))
        peptide.append(dict(**b,final_CN_A=distance,passes=gate['peptide_CN_min_A']<=distance<=gate['peptide_CN_max_A']))
    _,neighbors=excluded_pairs(edges)
    stereo=[]
    ccd_cache={}
    for record in p.read(ROOT/'inputs/residue_mapping.json'):
        if record['name'] not in ccd_cache:
            ccd_cache[record['name']]=p.MMCIF2Dict(task.prep.ROOT/'sources'/f"CCD_{record['name']}.cif")
        ccd=ccd_cache[record['name']]
        for atom in task.prep.rows(ccd,'_chem_comp_atom'):
            if atom.get('pdbx_stereo_config') not in ('R','S'):
                continue
            original=(record['cns_number'],atom['atom_id'])
            if original not in alias:
                continue
            center=alias[original]
            nb=sorted(k for k in neighbors[center] if k in source_in_topology)[:3]
            if len(nb)!=3:
                continue
            vi=signed_volume(before,center,nb);vf=signed_volume(after,center,nb)
            stereo.append(dict(atom=center,CCD_stereo=atom['pdbx_stereo_config'],neighbors=nb,initial_volume=vi,final_volume=vf,
                               sign_preserved=vi*vf>0))
    before_overlap=overlaps(before,edges);after_overlap=overlaps(after,edges)
    frozen=p.read(ROOT/'frozen_sources.json')
    changed=[file for file,h in frozen.items() if p.sha(Path(file))!=h]
    parameters=p.read(ROOT/'parameter_provenance.json')
    checks=dict(original_files_unchanged=not changed,parameters_unchanged=all(p.sha(Path(f))==h for f,h in parameters.items()),
        new_topology_matches_all_declared_bonds=topology['all_passed'], all_topology_atoms_retained=set(before)==set(after),
        observed_coordinates_restored_before_completion=completion_max<=gate['backbone_and_fixed_max_A'],
        fixed_atoms_preserved=fixed_max<=gate['backbone_and_fixed_max_A'],
        heavy_displacement_bounded=heavy_max<=gate['heavy_max_displacement_A'],
        covalent_distances_preserved=max(r['change_A'] for r in covalent)<=gate['crosslink_distance_change_A'],
        metal_geometry_preserved=max(r['change_A'] for r in metal)<=gate['backbone_and_fixed_max_A'],
        peptide_CN_geometry=all(r['passes'] for r in peptide),
        stereocenter_signs_preserved=bool(stereo) and all(r['sign_preserved'] for r in stereo),
        overlap_count_nonincreasing=len(after_overlap)<=len(before_overlap))
    energy=p.read(ROOT/'relaxation/energies.json')
    values=energy['values']
    checks['same_potential_energy_decreases']=values['AFTER'][0] <= values['BEFORE'][0]
    residues={r['cns_number']:r for r in p.read(ROOT/'inputs/residue_mapping.json')}
    outliers=[dict(**r,residue=residues[r['atom'][0]]) for r in moves if r['displacement_A']>gate['heavy_max_displacement_A']]
    changed_links=[r for r in covalent if r['change_A']>gate['crosslink_distance_change_A']]
    p.dump(ROOT/'out_of_gate_details.json',dict(displacements=outliers,covalent_changes=changed_links,
        interpretation='Exceeding source-preservation limits is not automatically chemical damage. The C401-C415 bridge shortens toward the installed S-S target 2.030 A; still not promoted under the frozen gate.'))
    summary=dict(checks=checks,all_geometry_gates_passed=all(checks.values()),frozen_file_count=len(frozen),changed_originals=changed,
        topology=topology,fixed_atom_max_displacement_A=fixed_max,observed_heavy_max_displacement_A=heavy_max,
        observed_heavy_RMS_displacement_A=float(np.sqrt(np.mean([r['displacement_A']**2 for r in moves]))),
        crosslink_max_distance_change_A=max(r['change_A'] for r in covalent),metal_max_distance_change_A=max(r['change_A'] for r in metal),
        stereocenters_checked=len(stereo),chirality_sign_changes=sum(not r['sign_preserved'] for r in stereo),
        peptide_bonds_checked=len(peptide),heavy_overlap_before=len(before_overlap),heavy_overlap_after=len(after_overlap),
        heavy_overlap_metric='Bondi-radius overlap >0.4 A; observed heavy atoms only, covalent/1-3 pairs and all metals excluded; not MolProbity clashscore.',
        fixed_region_overlap_after=sum(tuple(r['atom1']) in fixed and tuple(r['atom2']) in fixed for r in after_overlap),
        boundary_excluded_residue_count=len(boundary['excluded_cns_residues']),energy=energy,
        displacement_outlier_count=len(outliers),crosslink_change_outlier_count=len(changed_links),
        no_new_docking=True,no_MD=True,method_validated=False,docking_ready=False,
        status='conditional_receptor_geometry_prototype' if all(checks.values()) else 'failed_geometry_prototype',
        limits=['Incomplete neutral fragment ends are a fixed boundary approximation, not complete chemical caps.',
                'Missing loops, membrane and glycan extensions remain unresolved.',
                'No independent post-relaxation MolProbity or cryo-EM density validation. Official deposited clashscore cannot be assigned to the relaxed model.',
                'Geometry-only minimization omits solvent/electrostatics. No binding, affinity or activation claim.'])
    for name,data in [('summary',summary),('atom_displacements',moves),('covalent_geometry',covalent),('metal_geometry',metal),('peptide_geometry',peptide),('stereochemistry',stereo),('heavy_overlaps_before',before_overlap),('heavy_overlaps_after',after_overlap)]:
        p.dump(ROOT/(name+'.json'),data)
    # Only a qualified local prototype receives a final bundle; failures remain archived.
    if summary['all_geometry_gates_passed']:
        shutil.copyfile(ROOT/'topology/receptor.psf',ROOT/'final/receptor_7NXD.psf')
        # Restore experimental occupancy/B-factor metadata in exported derived coordinates.
        inv={v:k for k,v in alias.items()}
        lines=[]
        for line in (ROOT/'relaxation/relaxed.pdb').read_text().splitlines():
            if line.startswith(('ATOM  ','HETATM')):
                k=(int(line[22:26]),line[12:16].strip())
                if k in inv:
                    a=raw[inv[k]]
                    line=line[:54]+f'{a.occupancy:6.2f}{a.bfactor:6.2f}'+line[66:]
                lines.append(line)
        (ROOT/'final/receptor_7NXD_restrained.pdb').write_text('REMARK 900 CONDITIONAL GEOMETRY PROTOTYPE - NOT VALIDATED FOR DOCKING\n'+'\n'.join(lines)+'\nEND\n')
        shutil.copyfile(ROOT/'inputs/boundary_policy.json',ROOT/'final/boundary_exclusions.json')
    p.dump(ROOT/'final/use_policy.json',dict(status=summary['status'],docking_ready=False,MD_ready=False,method_validated=False,limits=summary['limits']))
    write_report(summary,covalent,metal)
    verification=dict(checks=checks,all_geometry_gates_passed=all(checks.values()),
        scripts={str(f):p.sha(f) for f in (Path(__file__),Path(task.__file__),p.REPO/'tests/test_a5b1_7nxd_topology_relax.py')},
        outputs={str(f):p.sha(f) for f in ROOT.rglob('*') if f.is_file() and f.name!='final_verification.json'})
    p.dump(ROOT/'final_verification.json',verification)
    p.dump(p.REPO/'docs'/f'{task.STEM}_summary.json',summary)
    p.dump(p.REPO/'docs'/f'{task.STEM}_verification.json',verification)
    shutil.copyfile(ROOT/'protocol.json',p.REPO/'config'/f'{task.STEM}_protocol.json')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('energy','topology','limits')},ensure_ascii=False),flush=True)


def write_report(s,covalent,metal):
    status='通过本轮预设几何检查' if s['all_geometry_gates_passed'] else '未通过本轮预设几何检查'
    e=s['energy']['values']
    rows=['# 7NXD专用拓扑与受约束局部修整','',f'日期：2026-11-19。结果：**{status}；尚未验证为可直接对接的受体。** 本轮只处理受体，没有新肽对接或动力学。','',
        '## 缺口和边界如何处理','',
        '保留原有6个连续蛋白片段，不填补4处内部缺口。HADDOCK采用不带电的NH/CO片段边界；这不是化学完整的ACE/NME封端，也不适用于直接启动溶剂化MD。',
        f"距片段端点Cα 8 Å内涉及的{s['boundary_excluded_residue_count']}个残基被列为边界排除区。固定全部蛋白主链、金属、已声明配位原子和边界区重原子；其余重原子使用强度10的CNS谐和位置约束。缺口体积、膜和未解析糖链仍然未知。",'',
        '## 从头生成的受体专用拓扑','',
        f"使用现有HADDOCK参数库，新PSF含{s['topology']['atom_count']}个原子，原有12805个重原子全部保留。核对37条二硫键、40条糖相关共价连接和1589条肽键，共{s['topology']['actual_cross_residue_bonds']}条跨残基共价键；没有额外跨缺口键。",
        '41条金属配位保留为几何关系，金属及其供体原子固定。没有套用4WK2 PSF，也没有调用会额外改变离子共价拓扑的运行时补丁。拓扑生成器自动判断的连接均与数据库声明逐项比较。',
        '自动生成曾漏掉β1 C401—C415二硫键：原S—S距离2.303 Å，超过默认2.2 Å探测阈值。根据7NXD明确声明的连接施加DISU补丁后，所有连接才匹配；原失败记录与补丁输入均保留，没有放宽自动探测阈值。',
        '全部已观测坐标在拓扑生成后恢复，再只优化补出的氢。随后进行最多2000步受约束的Powell最小化。使用键、角、二面角、范德华和位置约束项；为避免无溶剂静电造成收缩，本轮不启用静电项，因此只称为几何修整。','',
        '## 修整前后','',
        '| 指标 | 结果 |','|---|---:|',
        f"| 相同几何势能 | {e['BEFORE'][0]:.3f} → {e['AFTER'][0]:.3f} |",
        f"| 重原子范德华重叠对数 | {s['heavy_overlap_before']} → {s['heavy_overlap_after']} |",
        f"| 固定原子最大位移 | {s['fixed_atom_max_displacement_A']:.4f} Å |",
        f"| 原重原子最大位移／RMS位移 | {s['observed_heavy_max_displacement_A']:.3f}／{s['observed_heavy_RMS_displacement_A']:.3f} Å |",
        f"| 二硫键／糖共价键最大长度变化 | {s['crosslink_max_distance_change_A']:.4f} Å |",
        f"| 金属配位最大长度变化 | {s['metal_max_distance_change_A']:.4f} Å |",
        f"| 立体中心检查／符号反转 | {s['stereocenters_checked']}／{s['chirality_sign_changes']} |",'',
        '重叠指标使用重原子Bondi半径重叠>0.4 Å，排除共价和1–3原子对及全部金属；不是MolProbity clashscore。不能与原7NXD官方64.73直接比较，也不能声称官方碰撞评分已改善。能量下降同样不代表模型更接近真实结构。',
        f"修整后仍有{s['heavy_overlap_after']}对该定义下的重叠，其中{s['fixed_region_overlap_after']}对两端都在固定区。逐原子、共价键、金属配位和立体中心记录均归档。",'',
        '## 未通过门槛的具体原因','',
        f"{s['displacement_outlier_count']}个原重原子位移超过预设1.5 Å；最大位移来自β1 R541的NH2，为{s['observed_heavy_max_displacement_A']:.3f} Å，其余多数涉及NAG的乙酰基。具体原编号及糖位点见out_of_gate_details.json。",
        f"{s['crosslink_change_outlier_count']}条跨残基共价键长度变化超过预设0.2 Å：β1 C401—C415由2.303缩短到2.048 Å，变化0.256 Å。安装参数库的S—S平衡长度为2.030 Å，因此这项变化趋近力场目标，不能直接称为二硫键损坏。但它超过本轮保守的原坐标保持门槛，仍如实记为未通过。",
        '这两项门槛限制的是本轮受控修整幅度，不是结合真假的判定标准。未为获得通过结果放宽门槛，也未追加多次尝试来挑选通过者。', '',
        '## 使用结论','',
        '这是保留实验整体构象的局部几何原型。只有预设检查全部通过时才导出final下的坐标和PSF；无论是否通过，本轮都不将其自动标记为对接或MD就绪。',
        '正式筛选前仍须独立复核修整后的几何与参数适用性，并明确缺口附近的禁用范围、糖链和膜的不确定性。9条候选保留原ID与序列，没有新排名、结合证明或Gal-3功能结论。',
        f"3项算法测试通过；{len(s['checks'])}项结果检查中{sum(s['checks'].values())}项通过、{sum(not v for v in s['checks'].values())}项未通过。原有{s['frozen_file_count']}份冻结文件哈希未变。所有检查结果包括失败项均保存，未根据结果更改门槛。",
        '实现调试中曾因CNS指令语法不兼容产生两份无效计算尝试，均保存在relaxation/rejected_*目录。它们未被用于上述分析；修正后从相同原始坐标重新运行的有效计算才进入比较。这些重启不算独立科学重复。WSL临时目录丢失后从归档恢复，当前临时计算目录改用持久路径。','',
        f"归档：`{str(ROOT).replace('/mnt/e/','E:/')}`。",
        '本轮使用的中性片段边界定义见[HADDOCK官方拓扑文档](https://www.bonvinlab.org/haddock3/src/modules/topology/haddock.modules.topology.topoaa.html)，实际参数以已归档的本机文件为准。',
        '独立分支：`codex/a5b1-7nxd-topology-relax-20261119`；未合并、未推送。']
    text='\n'.join(rows)+'\n'
    (ROOT/'README.md').write_text(text,encoding='utf-8')
    (p.REPO/'docs'/f'{task.STEM}_report.md').write_text(text,encoding='utf-8')


if __name__=='__main__':
    main()
