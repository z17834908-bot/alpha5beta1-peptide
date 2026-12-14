import json
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import pytest

from peptide_design.runners import CommandRunner, export_package, import_package, windows_to_wsl
from peptide_design.schemas import PeptideDataError


def wait(runner, job, seconds=20, running=False):
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        result = runner.poll(job)
        if result['status'] not in ('pending','running') or (running and result['status']=='running'):
            return result
        time.sleep(.05)
    raise AssertionError(runner.poll(job))


@pytest.fixture
def runner(tmp_path):
    return CommandRunner(tmp_path/'作业 jobs', gpu_lock_dir=tmp_path/'gpu')


def test_output_paths_logs_and_reopen(runner, tmp_path):
    work = tmp_path/'中文 directory';work.mkdir()
    job=runner.submit([sys.executable,'-c',"from pathlib import Path; Path('产物.json').write_text('{}'); print('done')"],cwd=work)
    assert wait(runner,job)['status']=='completed'
    reopened=CommandRunner(runner.jobs_dir,gpu_lock_dir=runner.gpu_lock_dir)
    assert reopened.collect(job,['产物.json'])[0]['size_bytes']==2
    assert 'done' in (runner.jobs_dir/job/'stdout.log').read_text()
    with pytest.raises(PeptideDataError): reopened.collect(job,['../out'])


def test_fail_timeout_and_cancel(runner,tmp_path):
    fail=runner.submit([sys.executable,'-c','raise SystemExit(9)'],cwd=tmp_path,gpu=False)
    assert wait(runner,fail)['returncode']==9
    timed=runner.submit([sys.executable,'-c','import time;time.sleep(30)'],cwd=tmp_path,timeout_seconds=.5)
    assert wait(runner,timed)['status']=='timed_out'
    job=runner.submit([sys.executable,'-c','import time;time.sleep(30)'],cwd=tmp_path)
    assert wait(runner,job,running=True)['status']=='running'
    runner.cancel(job)
    assert wait(runner,job)['status']=='cancelled'
    assert not (runner.gpu_lock_dir/'gpu.lock').exists()


def test_gpu_queue_and_cancellation_does_not_touch_other_job(runner,tmp_path):
    first=runner.submit([sys.executable,'-c','import time;time.sleep(30)'],cwd=tmp_path)
    assert wait(runner,first,running=True)['status']=='running'
    other=runner.submit([sys.executable,'-c','import time;time.sleep(30)'],cwd=tmp_path,gpu=False)
    assert wait(runner,other,running=True)['status']=='running'
    second=runner.submit([sys.executable,'-c','print(2)'],cwd=tmp_path)
    time.sleep(.3)
    assert runner.poll(second)['status']=='pending'
    runner.cancel(first);assert wait(runner,first)['status']=='cancelled'
    assert wait(runner,second)['status']=='completed'
    assert runner.poll(other)['status']=='running'
    runner.cancel(other);assert wait(runner,other)['status']=='cancelled'


def test_argument_array_and_invalid_executable(runner,tmp_path):
    job=runner.submit([sys.executable,'-c','import sys;print(sys.argv[1])','$(echo bad); & x'],cwd=tmp_path)
    assert wait(runner,job)['status']=='completed'
    assert '$(echo bad); & x' in (runner.jobs_dir/job/'stdout.log').read_text()
    with pytest.raises(PeptideDataError): runner.submit('python -c x',cwd=tmp_path)
    with pytest.raises(PeptideDataError): runner.submit(['missing_executable_123'],cwd=tmp_path)
    assert windows_to_wsl('E:\\中文 space\\x')=='/mnt/e/中文 space/x'
    with pytest.raises(PeptideDataError): windows_to_wsl('../foo')


def test_external_identity_checksums_and_format(tmp_path):
    identity={'run_id':'demo','target_sha256':'a'*64,'candidate_ids':['c1']}
    (tmp_path/'result.json').write_text('{}')
    source=tmp_path/'output.zip'
    export_package(source,identity=identity,source_dir=tmp_path,relative_paths=['result.json'])
    validator={'.json':lambda b: json.loads(b)}
    assert import_package(source,destination=tmp_path/'good',expected_identity=identity,validators=validator)['identity']==identity
    with pytest.raises(PeptideDataError):
        import_package(source,destination=tmp_path/'wrong',expected_identity={**identity,'run_id':'other'},validators=validator)
    assert not (tmp_path/'wrong').exists()
    with pytest.raises(PeptideDataError):
        import_package(source,destination=tmp_path/'badformat',expected_identity=identity,validators={'.json':lambda b:False})
    with zipfile.ZipFile(source) as z: manifest=json.loads(z.read('manifest.json'))
    manifest['files'][0]['path']='../escape.json'
    with zipfile.ZipFile(tmp_path/'evil.zip','w') as z:
        z.writestr('manifest.json',json.dumps(manifest));z.writestr('../escape.json','{}')
    with pytest.raises(PeptideDataError):
        import_package(tmp_path/'evil.zip',destination=tmp_path/'evil',expected_identity=identity,validators=validator)
    manifest['files'][0]['path']='result.json'
    with zipfile.ZipFile(tmp_path/'tampered.zip','w') as z:
        z.writestr('manifest.json',json.dumps(manifest));z.writestr('result.json','{"changed":true}')
    with pytest.raises(PeptideDataError):
        import_package(tmp_path/'tampered.zip',destination=tmp_path/'tampered',expected_identity=identity,validators=validator)
    assert not (tmp_path/'tampered').exists()


def test_cancel_child_tree(tmp_path,runner):
    child="import time;from pathlib import Path;time.sleep(2);Path('child_survived').touch()"
    script="import subprocess,sys,time;subprocess.Popen([sys.executable,'-c',sys.argv[1]]);print('ready',flush=True);time.sleep(30)"
    job=runner.submit([sys.executable,'-c',script,child],cwd=tmp_path)
    assert wait(runner,job,running=True)['status']=='running'
    deadline=time.monotonic()+5
    while not (runner.jobs_dir/job/'stdout.log').read_text().strip() and time.monotonic()<deadline: time.sleep(.05)
    runner.cancel(job);assert wait(runner,job)['status']=='cancelled'
    time.sleep(2.2)
    assert not (tmp_path/'child_survived').exists()
