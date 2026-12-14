"""Query the public ColabFold MSA service once for both frozen receptor sequences.

Requests are serial, from this process only. Novel peptide sequences are not sent.
Existing receptor results are checksum-checked and reused.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    root=Path(args.output);root.mkdir(parents=True,exist_ok=True)
    record=json.loads(Path(args.manifest).read_text(encoding='utf-8'))['jobs'][0]
    chains=record['chains'][:2]
    receipt=root/'unpaired_receptors.json'
    if receipt.exists():
        result=json.loads(receipt.read_text())
        if result['sequence_hashes'] != [c['sequence_sha256'] for c in chains]:
            raise ValueError('Cached MSA belongs to other receptor sequences')
        for seq,msa in zip([c['sequence'] for c in chains],result['unpaired_msa']):
            if msa.splitlines()[1] != seq:
                raise ValueError('Cached MSA query differs')
        print('Reusing receptor MSA cache');return
    os.environ['JAX_PLATFORMS']='cpu'
    os.environ['MPLCONFIGDIR']=str(root/'matplotlib')
    from colabfold.batch import get_msa_and_templates
    unpaired,paired,seqs,copies,_=get_msa_and_templates(
        jobname='a5b1_full_ectodomain',query_sequences=[c['sequence'] for c in chains],
        a3m_lines=None,result_dir=root,msa_mode='mmseqs2_uniref_env',
        use_templates=False,custom_template_path=None,pair_mode='unpaired',
        user_agent='a5b1-local-screen/20261112')
    if seqs != [c['sequence'] for c in chains] or copies != [1,1] or len(unpaired)!=2:
        raise ValueError('Unexpected receptor MSA identities')
    result={'sequence_hashes':[c['sequence_sha256'] for c in chains],
            'unpaired_msa':unpaired,'paired_msa':paired,'templates_used':False,
            'method':'ColabFold public UniRef30/environment MSA; serial cached request',
            'database_snapshot':'service-selected; see raw response cache and request date',
            'novel_peptides_submitted':False}
    receipt.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'receptor_msa_rows':[s.count('>') for s in unpaired],
                      'receipt_sha256':hashlib.sha256(receipt.read_bytes()).hexdigest()}))


if __name__=='__main__':main()
