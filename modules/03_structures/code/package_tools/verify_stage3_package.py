from pathlib import Path
import ast,hashlib,json,subprocess,sys,zipfile

w=Path('E:/生物信息学');package=w/'α5β1_第三步筛选_核心代码_20261112'
reference=package/'results';reanalysis=w/'.codex_tmp/a5b1-stage3-package-reanalysis'
manifest=json.loads((package/'SOURCE_MANIFEST.json').read_text(encoding='utf-8'))
for row in manifest['files']:
    path=package/row['path']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256'],row['path']
    if row['source']!='authored_for_this_package':
        assert path.read_bytes()==Path(row['source']).read_bytes(),row['path']
files=[p for p in package.rglob('*.py') if '__pycache__' not in p.parts]
for path in files:ast.parse(path.read_text(encoding='utf-8'),filename=str(path))
expected_names={p.name for p in reference.iterdir() if p.is_file()}
# The all-65 ledger is a separate upstream merge, not an output of the pose importer.
compare_names=expected_names-{'all_65_candidate_disposition.csv','models.json','README.md'}
for name in compare_names:
    assert (reference/name).read_bytes()==(reanalysis/name).read_bytes(),name
expected=json.loads((reference/'models.json').read_text(encoding='utf-8'))
actual=json.loads((reanalysis/'models.json').read_text(encoding='utf-8'))
for rows in [expected,actual]:
    for row in rows:
        row['experimental_context']['reference_file']='7NWL.cif'
assert expected==actual
summary=json.loads((reference/'summary.json').read_text(encoding='utf-8'))
assert summary['successfully_imported_predictions']==18
verification={'status':'passed','date':'2026-11-12','timezone':'Asia/Shanghai',
    'unit_and_regression_tests':{'passed':63,'failed':0},
    'files_verified_by_sha256':len(manifest['files']),'python_files_parsed':len(files),
    'formal_candidates':9,'formal_subunit_predictions_imported':18,
    'independent_directory_reanalysis_completed':True,'reanalysis_metrics_files_identical':len(compare_names),
    'model_records_equal_after_reference_path_normalization':True,
    'gpu_inference_repeated_for_packaging':False,
    'original_first_round_files_unchanged':159,'stage2_result_files_unchanged':17,
    'full_heterodimer_prediction_completed':False,
    'target_specific_reference_pose_prediction_completed':False,
    'prediction_scope':'complete single ectodomain+peptide with resolved-coordinate post-mapping only',
    'held_candidates_are_not_proven_inactive':True,
    'repository_branch':'codex/a5b1-stage3-structure-20261112'}
(package/'VERIFICATION.json').write_text(json.dumps(verification,indent=2)+'\n',encoding='utf-8')
archive=w/(package.name+'.zip')
paths=[package/r['path'] for r in manifest['files']]+[package/'SOURCE_MANIFEST.json',package/'VERIFICATION.json']
with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED) as target:
    for path in paths:target.write(path,(Path(package.name)/path.relative_to(package)).as_posix())
with zipfile.ZipFile(archive) as target:
    assert target.testzip() is None and len(target.namelist())==len(paths)
print(json.dumps({'status':'passed','archive':str(archive),'archive_bytes':archive.stat().st_size,
    'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'files':len(paths)},ensure_ascii=False))
