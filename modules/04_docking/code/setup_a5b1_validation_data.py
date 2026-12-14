"""Fetch official CCP4 and Top8000 data for the isolated CCTBX validator."""
from concurrent.futures import ThreadPoolExecutor
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import urllib.request
import time

ROOT=Path(__file__).resolve().parents[2]/'peptide_runs/a5b1-7nxd-chemistry-recheck-20261119/independent_validation'
DATA=ROOT/'reference_data'


def main():
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['download','cache'])
    args=parser.parse_args()
    if args.action=='cache':
        import libtbx.load_env
        libtbx.env.add_repository(str(DATA))
        os.environ['MMTBX_CCP4_MONOMER_LIB']=str(DATA/'mon_lib')
        from mmtbx.command_line.rebuild_rotarama_cache import run
        run()
        return
    jobs=[]
    base='https://raw.githubusercontent.com/MonomerLibrary/monomers/master/'
    for path in ['list/mon_lib_list.cif','ener_lib.cif']+[f'{x[0].lower()}/{x}.cif' for x in ('ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL')]:
        jobs.append((DATA/'mon_lib'/path,base+path))
    base='https://raw.githubusercontent.com/rlabduke/reference_data/master/Top8000/'
    # Names used by the installed CCTBX Top8000 evaluators.
    rotamers='arg asn asp cys gln glu his ile leu lys met phetyr pro ser thr trp val'.split()
    ramas='general-noGPIVpreP gly-sym cispro transpro prepro-noGP ileval-nopreP'.split()
    for kind,values in [('rotamer',rotamers),('ramachandran',ramas)]:
        for name in sorted(values):
            file=('rota8000-' if kind=='rotamer' else 'rama8000-')+name+'.data'
            jobs.append((DATA/'rotarama_data'/file,base+f'Top8000_{kind}_pct_contour_grids/'+file))
    def get(job):
        target,url=job;target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists():
            for attempt in range(3):
                try:
                    with urllib.request.urlopen(url,timeout=40) as response:payload=response.read()
                    target.write_bytes(payload)
                    break
                except Exception:
                    if attempt==2:raise
                    time.sleep(1)
        print('Fetched '+target.name,flush=True)
        return dict(path=str(target),url=url,sha256=hashlib.sha256(target.read_bytes()).hexdigest(),bytes=target.stat().st_size,checked_UTC=datetime.now(timezone.utc).isoformat())
    with ThreadPoolExecutor(max_workers=4) as pool:
        receipts=list(pool.map(get,jobs))
    (ROOT/'reference_data_receipts.json').write_text(json.dumps(receipts,indent=2)+'\n')
    print('Reference tables ready:',len(receipts),flush=True)


if __name__=='__main__':main()
