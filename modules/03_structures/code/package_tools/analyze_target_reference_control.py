from pathlib import Path
import hashlib,json,sys
sys.path.insert(0,'E:/生物信息学/Script/src')
from peptide_design.structures.interfaces import (evaluate_prediction,provisional_flags,read_structure,
    pair_geometry,chain_sequence,site_jaccard)
from peptide_design.structures.context import sequence_map

w=Path('E:/生物信息学');root=w/'peptide_runs/a5b1-stage3-20261112';folder=root/'quality_control/target_RGDNP_headpiece_95'
control=json.loads((folder/'control.json').read_text(encoding='utf-8'))
state=json.loads((root/'jobs/99166dc6d78d4143b29015c116367c6a/status.json').read_text())
assert state['status']=='completed'
reference=read_structure(w/'目标一_参考资料_未经导师确认/3VI4.cif')
native_sites={}
for chain,native in zip(control['chains'][:2],['C','D']):
    mapping=sequence_map(chain['sequence'],chain_sequence(reference[native]));inverse={j:i for i,j in mapping.items()}
    geometry=pair_geometry(reference['G'],reference[native])
    native_sites[chain['role']]=sorted(chain['canonical_start']+inverse[i-1] for i in geometry['right_contact_residues_1based'] if i-1 in inverse)
thresholds={'peptide_mean_plddt_min':70,'contact_peptide_residues_min':3,
            'bidirectional_contact_pair_pae_mean_max_A':10,'severe_overlap_pairs_max':0}
models=[]
for score in sorted((folder/'output').glob('*scores_rank*.json')):
    pdb=score.with_name(score.name.replace('_scores_','_unrelaxed_')).with_suffix('.pdb')
    metrics=evaluate_prediction(pdb,score,control['chains'])
    metrics.update(score_file=score.relative_to(root).as_posix(),score_sha256=hashlib.sha256(score.read_bytes()).hexdigest(),
                   review_flags=provisional_flags(metrics,thresholds),
                   native_contact_site_jaccard=site_jaccard(native_sites,metrics['contact_sites_canonical']))
    models.append(metrics)
assert len(models)==2
result={'scope':'separate sequence-only structure-derived RGDNP reference control, not a formal research candidate',
        'chain_lengths':[623,445,5],'reference_sequence':'RGDNP','native_source':'3VI4 deposited entity 5; native resolved G-chain RGDN fragment',
        'native_resolved_contact_sites_canonical':native_sites,'models':models,
        'no_binding_or_activation_claim':True,'same_background_as_research_candidates':False,
        'limitations':control['limitations']}
(folder/'analysis.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
minimum=min(m['peptide_mean_plddt'] for m in models);maximum=max(m['peptide_mean_plddt'] for m in models)
clear=sum(not m['review_flags'] for m in models)
text='\n## 针对性结构来源参考对照\n\n'
text+='另外使用原有冻结头部输入（α5 623 aa、β1 445 aa）与3VI4登记的5 aa `RGDNP`序列做两个种子预测，明确是独立参考对照，未并入9条候选或18个正式结果。\n\n'
text+=f'参考肽平均pLDDT为{minimum:.2f}–{maximum:.2f}；{clear}/2个种子未触发本轮基础肽界面审阅标记。原始结果与完整解释见 `../quality_control/target_RGDNP_headpiece_95/analysis.json`。\n\n'
if not clear:
    text+='参考序列在这个简化预测体系中也没有获得达到上述门槛的肽姿态。因此，本轮候选未通过尤其不能作为“没有结合能力”的证据，方法对该类短肽/受体体系的能力仍有限。\n\n'
else:
    text+='参考对照仅提供方法探索信息；不能将其分数直接用于估计研究候选的结合概率。\n\n'
text+='该对照的肽长、双头部构建体与研究候选的15 aa/单完整胞外亚基背景不同；原生端基化学未独立核验，离子/糖链/Fab也未表示。它不是灵敏度或特异度基准，也不验证激活。\n'
report=root/'reports/README.md';report.write_text(report.read_text(encoding='utf-8')+text,encoding='utf-8')
execution=json.loads((root/'execution_summary.json').read_text(encoding='utf-8'))
execution.update(target_reference_control_predictions=2,target_reference_control_scope='explicit dual-head reference only, 623+445+5 aa',
                 target_reference_control_peptide_mean_plddt_range=[minimum,maximum],
                 target_reference_control_clear_review_seed_count=clear)
(root/'execution_summary.json').write_text(json.dumps(execution,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
doc=w/'Script/docs/a5b1_stage3_structural_screening_20261112.md'
doc.write_text(doc.read_text(encoding='utf-8')+'\n补充结构来源参考对照：双头部623/445 aa＋RGDNP5 aa，两个种子，未混入正式候选统计。参考肽平均pLDDT范围'+f'{minimum:.2f}–{maximum:.2f}。该对照构建体/肽长/化学背景与正式候选不同，不能作为灵敏度/特异度估计。\n',encoding='utf-8')
print(json.dumps({'reference_control_peptide_plddt_range':[minimum,maximum],'clear_seeds':clear,'research_candidates_unchanged':9}))
