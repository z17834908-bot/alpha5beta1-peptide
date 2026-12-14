"""Run in the isolated CCTBX environment; no HADDOCK dependency."""
import argparse
import io
import json
from pathlib import Path
import importlib.metadata
import os
import libtbx.load_env
import iotbx.pdb
from mmtbx.validation.rotalyze import rotalyze
from mmtbx.validation.ramalyze import ramalyze


def main():
    parser=argparse.ArgumentParser();parser.add_argument('input',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    data=args.output.parent/'reference_data'
    libtbx.env.add_repository(str(data))
    os.environ['MMTBX_CCP4_MONOMER_LIB']=str(data/'mon_lib')
    hierarchy=iotbx.pdb.input(file_name=str(args.input)).construct_hierarchy()
    output=dict(input=str(args.input),cctbx_version=importlib.metadata.version('cctbx-base'))
    for key,validator in [('rotamers',rotalyze),('ramachandran',ramalyze)]:
        result=validator(pdb_hierarchy=hierarchy,outliers_only=False,out=io.StringIO())
        output[key]=json.loads(result.as_JSON())
    args.output.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:v.get('summary_results') for k,v in output.items() if isinstance(v,dict)}),flush=True)


if __name__=='__main__':
    main()
