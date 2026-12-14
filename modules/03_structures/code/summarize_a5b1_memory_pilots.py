"""Rebuild an evidence summary from allocator pilot receipts, logs and HLO dumps."""
import argparse
import datetime as dt
import json
from pathlib import Path
import re


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8')) if path.exists() else None


def summarize(root):
    rows = []
    for job_file in sorted(root.glob('*/job.json')):
        pilot = job_file.parent
        job = read_json(job_file)
        supervision = read_json(pilot/'supervision.json')
        receipt = read_json(pilot/'receipt.json')
        log = (pilot/'output/log.txt').read_text(encoding='utf-8', errors='replace') if (pilot/'output/log.txt').exists() else ''
        stderr = (pilot/'stderr.log').read_text(encoding='utf-8', errors='replace') if (pilot/'stderr.log').exists() else ''
        if supervision is None:
            status = 'unresolved_process_state'
        elif supervision['exit_code'] == 0 and supervision['validation']['passed']:
            status = 'artifacts_validated'
        elif supervision['exit_code'] == 124:
            status = 'diagnostic_timeout'
        elif 'RESOURCE_EXHAUSTED' in log + stderr or 'CUDA_ERROR_OUT_OF_MEMORY' in log + stderr:
            status = 'gpu_oom'
        else:
            status = 'execution_error'
        cycles = []
        for line in log.splitlines():
            match = re.search(r'recycle=(\d+) pLDDT=([\d.]+) pTM=([\d.]+) ipTM=([\d.]+)', line)
            if match:
                cycles.append({'cycle': int(match[1]), 'plddt': float(match[2]), 'ptm': float(match[3]),
                               'iptm': float(match[4]), 'log_line': line})
        profiles = []
        for report_path in sorted(pilot.glob('hlo/*memory-usage-report.txt')):
            match = re.search(r'Total bytes: (\d+)', report_path.read_text(encoding='utf-8'))
            assignment_path = report_path.with_name(report_path.name.replace('-memory-usage-report', '-buffer-assignment'))
            allocations = []
            if assignment_path.exists():
                for number, size, kind in re.findall(r'^allocation (\d+): size (\d+),?([^\n]*)', assignment_path.read_text(encoding='utf-8'), re.M):
                    allocations.append({'allocation':int(number), 'bytes':int(size), 'kind':kind.strip()})
            profiles.append({'report': str(report_path), 'compiler_total_allocation_bytes':int(match[1]) if match else None,
                             'largest_allocations':sorted(allocations, key=lambda value:value['bytes'], reverse=True)[:5]})
        rows.append({'pilot':pilot.name, 'kind':job['kind'], 'allocator':job['allocator'], 'status':status,
                     'seed':job['seed'], 'start_utc':job['start_utc'], 'input_sha256':job['input_sha256'],
                     'adapter_sha256':job['adapter_sha256'], 'supervision':supervision, 'receipt_status':receipt.get('status') if receipt else None,
                     'packages':receipt.get('packages') if receipt else None,
                     'weight_hashes_verified':len(receipt.get('weights_verified',[])) if receipt else 0,
                     'partial_recycles':cycles, 'hlo_profiles':profiles,
                     'experimental_adapter':receipt.get('experimental_output_boundary') if receipt else None,
                     'job_file':str(job_file), 'supervision_file':str(pilot/'supervision.json')})
    successful_full = [row for row in rows if row['kind']=='full' and row['status']=='artifacts_validated']
    result = {'generated_utc':dt.datetime.now(dt.timezone.utc).isoformat(), 'pilots':rows,
              'full_three_chain_predictions_completed':len(successful_full),
              'generic_controls_completed':sum(row['kind']=='control' and row['status']=='artifacts_validated' for row in rows),
              'target_controls_computationally_completed':sum(row['kind']=='target' and row['status']=='artifacts_validated' for row in rows),
              'control_comparison':read_json(root/'control_comparison.json'),
              'candidate_biological_rejection_allowed':False,
              'binding_or_activation_validated':False,
              'compiler_memory_note':'Compiler allocation reports and 5-second whole-device samples are different measurements; neither is an exact total runtime minimum.'}
    (root/'execution_summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',required=True,type=Path)
    args=parser.parse_args()
    summary=summarize(args.root.resolve())
    print(json.dumps({'pilots':len(summary['pilots']), 'full_completed':summary['full_three_chain_predictions_completed'],
                      'controls_completed':summary['generic_controls_completed']},indent=2))


if __name__=='__main__':
    main()
