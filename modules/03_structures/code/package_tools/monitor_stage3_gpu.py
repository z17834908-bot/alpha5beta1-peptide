from pathlib import Path
import csv,json,subprocess,sys,time
import psutil

root=Path(sys.argv[1])
status=root/'jobs'/sys.argv[2]/'status.json'
output=root/'device_telemetry.csv'
with output.open('x',newline='',encoding='utf-8') as handle:
    writer=csv.writer(handle)
    writer.writerow(['sample_unix_time','device_total_used_MiB','device_free_MiB','gpu_utilization_percent','host_available_memory_GiB','job_status'])
    for _ in range(1500):
        job=json.loads(status.read_text())
        result=subprocess.run(['nvidia-smi','--query-gpu=memory.used,memory.free,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=10)
        values=[x.strip() for x in result.stdout.strip().split(',')]
        writer.writerow([time.time(),*(values if len(values)==3 else ['NA']*3),psutil.virtual_memory().available/2**30,job['status']]);handle.flush()
        if job['status'] not in ('pending','running'):break
        time.sleep(5)
