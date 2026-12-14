from pathlib import Path
import io,lzma,pickle,numpy as np,json,csv

# Only the already downloaded official ColabFold test fixture is read here.
# Old JAX array pickle metadata is converted to NumPy, without changing values.
def reconstruct(fun,args,arr_state,aval_state):
    value=fun(*args);value.__setstate__(arr_state);return value
class LegacyArrays(pickle.Unpickler):
    def find_class(self,module,name):
        if module=='jax._src.array' and name=='_reconstruct_array':return reconstruct
        return super().find_class(module,name)
w=Path('E:/生物信息学');folder=w/'小肽设计资源包/sources/unpacked/ColabFold/test-data/complex/3G5O_A_3G5O_B'
f=LegacyArrays(io.BytesIO(lzma.open(folder/'model_feat.pkl.xz').read())).load()
r=LegacyArrays(io.BytesIO(lzma.open(folder/'model_pred.pkl.xz').read())).load()
print({k:(getattr(v,'shape',None),str(getattr(v,'dtype',''))) for k,v in f.items() if k in ['msa','deletion_matrix','deletion_matrix_int','asym_id','aatype']})
print('reference_plddt',np.mean(r['plddt']))
print('asym',np.unique(f['asym_id'],return_counts=True))
msa=np.asarray(f['msa']);alphabet='ARNDCQEGHILKMFPSTWYVX-'
query=''.join(alphabet[i] for i in msa[0]);print('query',query)
source=w/'小肽设计资源包/sources/unpacked/ColabFold/test-data/complex/input.csv'
with source.open() as handle:row=next(x for x in csv.DictReader(handle) if ':' in x['sequence'])
assert query==row['sequence'].replace(':','')
root=w/'peptide_runs/a5b1-stage3-20261112/quality_control';root.mkdir(exist_ok=False)
text='#93,87\t1,1\n>queryA\tqueryB\n'+query+'\n'
for i,seq in enumerate(msa[1:]):
    sequence=''.join(alphabet[x] for x in seq)
    if set(sequence)=={'-'}:continue
    text+=f'>official_hit_{i}A\tofficial_hit_{i}B\n{sequence}\n'
(root/'official_control.a3m').write_text(text,encoding='utf-8')
(root/'source_reference.json').write_text(json.dumps({'source':'official ColabFold complex/3G5O fixture','reference_mean_plddt':float(np.mean(r['plddt'])),'msa_shape':list(msa.shape),'note':'Same known input used to check inference quality; different model versions/seeds are not expected to be identical'},indent=2),encoding='utf-8')
