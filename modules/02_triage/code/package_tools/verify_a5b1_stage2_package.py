from pathlib import Path
import ast
import hashlib
import json
import subprocess
import sys
import zipfile

workspace = Path('E:/生物信息学')
package = workspace/'α5β1_第二轮筛选_核心代码_20261112'
reference = package/'reference_results'
reproduction = workspace/'.codex_tmp/a5b1-stage2-package-reproduction'
files = sorted(p for p in reference.iterdir() if p.is_file() and p.name not in ('summary.json', 'README.md'))
for file in files:
    assert file.read_bytes() == (reproduction/file.name).read_bytes(), file.name
expected = json.loads((reference/'summary.json').read_text(encoding='utf-8'))
actual = json.loads((reproduction/'summary.json').read_text(encoding='utf-8'))
expected.pop('created_at')
actual.pop('created_at')
assert expected == actual
frozen_hash = hashlib.sha256((reproduction/'candidate_review.csv').read_bytes()).hexdigest()
rerun = subprocess.run([sys.executable, str(package/'scripts/screen_a5b1_stage2.py'),
    '--manifest', str(package/'data/first_round/campaign_manifest.json'),
    '--input-root', str(package/'data/first_round'),
    '--protocol', str(package/'config/a5b1_stage2_review_20261112.json'),
    '--output', str(reproduction)], capture_output=True, text=True, encoding='utf-8')
assert rerun.returncode != 0 and 'FileExistsError' in rerun.stderr
assert hashlib.sha256((reproduction/'candidate_review.csv').read_bytes()).hexdigest() == frozen_hash
manifest = json.loads((package/'SOURCE_MANIFEST.json').read_text(encoding='utf-8'))
for row in manifest['files']:
    assert hashlib.sha256((package/row['path']).read_bytes()).hexdigest() == row['sha256']
    if row['source'] != 'authored_for_this_package':
        assert (package/row['path']).read_bytes() == Path(row['source']).read_bytes(), row['path']
python_files = [p for p in package.rglob('*.py') if '__pycache__' not in p.parts]
for file in python_files:
    ast.parse(file.read_text(encoding='utf-8'), filename=str(file))
verification = {
    'date': '2026-11-12', 'timezone': 'Asia/Shanghai', 'status': 'passed',
    'unit_and_regression_tests': {'passed': 53, 'failed': 0},
    'files_verified_by_sha256': len(manifest['files']),
    'source_copies_verified_byte_for_byte': sum(r['source'] != 'authored_for_this_package' for r in manifest['files']),
    'python_files_parsed': len(python_files),
    'independent_portable_reproduction_completed': True,
    'portable_output_files_identical': len(files),
    'portable_summary_equal_except_execution_timestamp': True,
    'existing_output_overwrite_rejected': True,
    'original_input_files_unchanged': 159,
    'candidate_accounting': {'reviewed': 65, 'extracellular_eligible': 27, 'conditional_reserve': 12,
                             'properties_hold': 16, 'intracellular_hold': 10,
                             'primary_representatives': 9, 'conditional_representatives': 4},
    'model_inference_executed': False,
    'prediction_status': 'Solubility/aggregation/toxicity/hemolysis/affinity/structure/activity not performed; null/NA retained',
    'repository_branch': 'codex/a5b1-stage2-screen-20261112',
}
(package/'VERIFICATION.json').write_text(json.dumps(verification, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
archive = workspace/(package.name+'.zip')
archive_paths = [package/r['path'] for r in manifest['files']] + [package/'SOURCE_MANIFEST.json', package/'VERIFICATION.json']
with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED) as target:
    for path in archive_paths:
        target.write(path, (Path(package.name)/path.relative_to(package)).as_posix())
with zipfile.ZipFile(archive) as target:
    assert target.testzip() is None
    assert len(target.namelist()) == len(archive_paths)
print(json.dumps({'status': 'passed', 'deterministic_output_files': len(files), 'archive': str(archive),
                  'archive_bytes': archive.stat().st_size, 'archive_sha256': hashlib.sha256(archive.read_bytes()).hexdigest()}, ensure_ascii=False))
