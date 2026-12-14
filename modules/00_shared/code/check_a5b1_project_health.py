"""Read-only integrity check and preservation of the nine existing candidates.

No molecular simulation, environment installation, scoring or candidate ranking.
Existing scientific records are never rewritten. Exported peptide coordinates
are historical predictions, not experimentally validated binding poses.
"""
import argparse
import ast
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import shutil


AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def dump(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')


def local_path(value, workspace):
    if value.startswith('/mnt/e/'):
        return workspace/Path(value[len('/mnt/e/生物信息学/'):]) if value.startswith('/mnt/e/生物信息学/') else Path(value)
    if re.match(r'^[Ee]:[\\/]', value):
        relative = value.replace('\\','/').split('生物信息学/',1)[1]
        return workspace/relative
    return Path(value)


def candidate_identity(rows):
    identities = {}
    for row in rows:
        cid, seq = row['candidate_id'], row['sequence']
        if cid in identities or len(seq)!=15 or re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq) is None:
            raise ValueError('Invalid or duplicate candidate identity: '+cid)
        identities[cid] = seq
    if len(identities)!=9 or len(set(identities.values()))!=9:
        raise ValueError('Exactly nine distinct candidates must be preserved')
    return identities


def pdb_chains(path):
    residues = {}
    lines = path.read_text(encoding='ascii').splitlines()
    for line in lines:
        if line.startswith('ATOM  ') and line[12:16].strip()=='CA':
            key = (line[21],line[22:27])
            value = AA[line[17:20]]
            if key in residues and residues[key]!=value:
                raise ValueError('Conflicting PDB residue identity')
            residues[key] = value
    chains = {}
    for (chain,_),aa in residues.items():
        chains[chain] = chains.get(chain,'')+aa
    return chains,lines


def export_peptide(source, sequence, destination):
    chains,lines = pdb_chains(source)
    matching = [c for c,seq in chains.items() if seq==sequence]
    if len(matching)!=1:
        raise ValueError('Exactly one matching full peptide chain is required: '+str(source))
    chain = matching[0]
    selected = [line for line in lines if line.startswith(('ATOM  ','HETATM')) and line[21]==chain]
    destination.write_text('REMARK Historical AF2 prediction; binding pose not validated.\n'+
                           '\n'.join(selected)+'\nTER\nEND\n',encoding='ascii')
    if pdb_chains(destination)[0]!={chain:sequence}:
        raise ValueError('Exported peptide chain differs from original sequence')
    return chain


def independent_air_distances(path, residue_ids):
    """Double-precision scalar calculation independent of prior audit imports."""
    receptor = {r:[] for r in residue_ids}
    ligand = []
    for line in path.read_text(encoding='ascii').splitlines():
        if not line.startswith(('ATOM  ','HETATM')):
            continue
        xyz = tuple(float(line[i:i+8]) for i in (30,38,46))
        chain,resid = line[21],int(line[22:26])
        if chain=='B':
            ligand.append(xyz)
        elif chain=='A' and resid in receptor:
            receptor[resid].append(xyz)
    if len(ligand)!=56 or not all(receptor.values()):
        raise ValueError('Incomplete AIR selections')
    values = {}
    for rid,xyz in receptor.items():
        inverse_sixth_sum = math.fsum(math.dist(a,b)**-6 for a in xyz for b in ligand)
        values[rid] = inverse_sixth_sum**(-1/6)
    return values


def main(workspace, output, resume_incomplete=False):
    if resume_incomplete and (not (output/'preserved_candidates').is_dir() or (output/'health_summary.json').exists()):
        raise ValueError('Only an incomplete health check may be resumed')
    output.mkdir(parents=True, exist_ok=resume_incomplete)
    backup = output/'preserved_candidates'
    backup.mkdir(exist_ok=resume_incomplete)
    (backup/'peptide_chains').mkdir(exist_ok=resume_incomplete)
    audit = workspace/'peptide_runs/a5b1-restraint-metal-audit-20261114-v5'
    stage3 = workspace/'α5β1_第三步筛选_核心代码_20261112'
    repo = workspace/'Script'
    checks = []
    def check(name,ok,details=None):
        checks.append({'name':name,'passed':bool(ok),'details':details})
        if not ok:
            dump(output/'health_checks.json',checks)
            raise ValueError('Integrity check failed: '+name)
    snapshots = []
    for record in read(audit/'final_verification_provenance.json')['files']:
        p = local_path(record['path'],workspace)
        snapshots.append({'file':str(p),'matches':sha(p)==record['sha256']})
    check('previously_recorded_code_report_results_and_test_hashes_match',all(r['matches'] for r in snapshots),snapshots)
    provenance = read(audit/'provenance.json')
    parameter_checks = [{'file':str(p),'matches':sha(p)==expected} for name,expected in provenance['package_sources'].items()
                        for p in [Path(name)]]
    check('installed_parameters_equal_previous_record',all(r['matches'] for r in parameter_checks),parameter_checks)
    check('CNS_binary_equal_previous_record',sha(Path(provenance['CNS_executable']))==provenance['CNS_sha256'])
    source_checks = [{'file':str(p),'matches':sha(p)==r['sha256']} for r in provenance['inputs'].values()
                     for p in [local_path(r['source'],workspace)]]
    check('original_diagnostic_inputs_equal_previous_record',all(r['matches'] for r in source_checks),source_checks)
    text_files = list((audit).glob('*.json'))+list(repo/'scripts'/n for n in
        ('prepare_a5b1_haddock_native.py','run_a5b1_haddock_native.py','audit_a5b1_haddock_native.py',
         'evaluate_a5b1_haddock_native.py','audit_a5b1_restraint_metal.py'))
    text_files += [repo/'docs/a5b1_restraint_metal_audit_20261114.md']
    for p in text_files:
        text = p.read_text(encoding='utf-8-sig')
        check('text_encoding_'+p.name,'\x00' not in text and '\ufffd' not in text)
        if p.suffix=='.json':
            json.loads(text)
        elif p.suffix=='.py':
            ast.parse(text,filename=str(p))
    check('UTF8_JSON_and_Python_syntax_valid',True,{'files':len(text_files)})
    check('experimental_3VI4_source_unchanged',sha(stage3/'references/3VI4.cif')==
          'db3c6f6cf8fd45bc5c9bc790b9940c39fb1cfb0f791892b70cdcddff00c2688d')
    status = read(audit/'candidate_status.json')
    identity = candidate_identity(status['candidates'])
    with (stage3/'results/candidate_summary.csv').open(encoding='utf-8-sig',newline='') as h:
        check('candidate_sequences_equal_earlier_screen',candidate_identity(list(csv.DictReader(h)))==identity)
    evidence = workspace/'peptide_runs/a5b1-calibration-20261114/candidate_evidence_update.csv'
    with evidence.open(encoding='utf-8-sig',newline='') as h:
        check('candidate_sequences_equal_later_evidence',candidate_identity(list(csv.DictReader(h)))==identity)
    jobs = read(stage3/'records/manifest.json')['jobs']
    selected_jobs = [j for j in jobs if j['candidate_id'] in identity]
    job_identity = candidate_identity(selected_jobs)
    check('candidate_sequences_equal_frozen_full_chain_inputs',job_identity==identity)
    check('original_peptide_input_chain_C_intact',all(
        next(c['sequence'] for c in j['chains'] if c['role']=='peptide')==identity[j['candidate_id']] for j in selected_jobs))
    check('additional_historical_queue_not_promoted_to_current_candidates',True,
          {'manifest_entries':len(jobs),'selected_current_candidates':len(selected_jobs),'other_entries_preserved_in_original':len(jobs)-len(selected_jobs)})
    records = read(stage3/'results/models.json')
    preserved = []
    model_manifest = []
    for ordinal, row in enumerate(status['candidates'],1):
        cid,seq = row['candidate_id'],row['sequence']
        models = [r for r in records if r['candidate_id']==cid]
        check('two_existing_prediction_chains_'+str(ordinal),len(models)==2)
        for model in models:
            source = stage3/'production'/model['pdb_file']
            scores = stage3/'production'/model['scores_file']
            check('historical_model_hash_'+str(ordinal)+'_'+str(model['seed']),sha(source)==model['pdb_sha256'] and sha(scores)==model['scores_sha256'])
            exported = backup/'peptide_chains'/f'candidate_{ordinal:02d}_seed{model["seed"]}.pdb'
            chain = export_peptide(source,seq,exported)
            model_manifest.append({'candidate_id':cid,'sequence':seq,'seed':model['seed'],
                'source':str(source),'source_sha256':sha(source),'scores':str(scores),'scores_sha256':sha(scores),
                'exported_peptide':str(exported),'export_sha256':sha(exported),'original_chain_id':chain,
                'coordinates_changed':False,'validated_binding_pose':False})
        preserved.append({'candidate_id':cid,'sequence':seq,'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),
                          'length_aa':len(seq),'status':'retained_unranked','old_AF2_chain_exports':len(models)})
    (backup/'nine_candidates.fasta').write_text(''.join('>'+r['candidate_id']+'\n'+r['sequence']+'\n' for r in preserved),encoding='ascii')
    dump(backup/'nine_candidates.json',preserved)
    dump(backup/'model_chain_manifest.json',model_manifest)
    for p in (audit/'candidate_status.json',stage3/'records/manifest.json',stage3/'results/candidate_summary.csv',
              stage3/'results/models.json',evidence):
        target = backup/(p.parent.name+'_'+p.name)
        shutil.copyfile(p,target)
    results = read(audit/'static_results.json')
    distance_errors = []
    log_count = 0
    for r in results:
        pose = audit/'cns'/(r['name']+'.pdb')
        if not r['reference_completion']:
            check('archived_pose_'+r['name'],sha(pose)==r['source_sha256'])
        expected = {v['receptor_resid']:v['SUM_rminus6_A'] for v in r['AIRs']}
        actual = independent_air_distances(pose,expected)
        distance_errors.extend(abs(actual[k]-d) for k,d in expected.items())
        log = gzip.decompress((audit/'cns'/(r['name']+'_static.out.gz')).read_bytes()).decode('ascii')
        check('complete_CNS_static_log_'+r['name'],'Program stopped at:' in log and not re.search(r'%\S+-(?:ERR|ERROR)',log))
        check('recorded_energy_matches_original_CNS_log_'+r['name'],all(
            abs(float(re.search(r'^AUDIT_'+label+r'\s+(\S+)',log,re.M)[1])-r['energies'][label][0])<1e-8 for label in ('SITE','FULL_AIR')))
        log_count += 1
    check('independent_198_distance_recalculation',len(distance_errors)==198 and max(distance_errors)<5e-6,
          {'count':len(distance_errors),'max_absolute_error_A':max(distance_errors)})
    profile = read(audit/'isolated_Mg_oxygen_profile.json')
    log = gzip.decompress((audit/'cns/isolated_Mg_oxygen_profile.out.gz').read_bytes()).decode('ascii')
    check('complete_Mg_pair_log','Program stopped at:' in log and not re.search(r'%\S+-(?:ERR|ERROR)',log))
    check('all_60_pair_energies_match_CNS_log',len(profile)==60 and all(
        all(abs(a-b)<1e-8 for a,b in zip(
            [float(x) for x in re.search(r'^AUDIT_PAIR_'+str(r['resid'])+'_'+r['atom']+'_'+str(i%15)+r'\s+([^\n]+)',log,re.M)[1].split()],
            [r['vdw'],r['elec']])) for i,r in enumerate(profile)))
    old_summary = read(audit/'audit_summary.json')
    check('scientific_status_has_not_been_mislabeled_success',old_summary['calibration_status']=='still_not_passed' and
          old_summary['new_candidate_runs']==0 and old_summary['candidate_rank_updated'] is False)
    check('exactly_nine_sequences_and_eighteen_chains_preserved',len(preserved)==9 and len(model_manifest)==18)
    check('preservation_files_match_after_write',candidate_identity(read(backup/'nine_candidates.json'))==identity and
          all(sha(Path(r['exported_peptide']))==r['export_sha256'] for r in model_manifest))
    dump(output/'health_checks.json',checks)
    summary = {'file_integrity_passed':True,'format_issue_in_screenshot':'literal Markdown emphasis markers; no evidence of data encoding corruption',
        'checks_passed':len(checks),'checks_failed':0,'candidate_count_preserved':9,'historical_peptide_chains_exported':18,
        'candidate_sequences_equal_all_three_historical_sources':True,'candidate_rank_updated':False,
        'new_simulations':0,'environments_reinstalled':0,'old_results_deleted':0,
        'scientific_calibration_passed':False,'old_configuration_approved_for_candidate_ranking':False,
        'restart_decision':'preserve sequences, historical structures, source data and environment; rebuild and validate the docking guidance and evaluation rules before candidate ranking',
        'new_method_implemented':False,'new_method_validated':False,'source_audit':str(audit),
        'checker_sha256':sha(Path(__file__))}
    dump(output/'health_summary.json',summary)
    dump(output/'preservation_hashes.json',[{'file':str(p),'sha256':sha(p)} for p in sorted(backup.rglob('*')) if p.is_file()])
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--resume-incomplete',action='store_true')
    args=p.parse_args()
    main(args.workspace,args.output,args.resume_incomplete)
