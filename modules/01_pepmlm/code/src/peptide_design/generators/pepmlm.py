"""Offline PepMLM adapter following upstream top-k masked-token sampling."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import time

from ..candidates import CandidateRegistry, STANDARD_AA
from ..schemas import PeptideDataError
from ..state import RunDirectoryLock, atomic_write_json

SOURCE_REVISION = "3169c4920f8c"


def _error(message, code="input.invalid"):
    return PeptideDataError(code, message, next_action="Correct the local model/input configuration; do not truncate the receptor or replace failed generation with random sequences.")


def _sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


class PepMLMGenerator:
    def __init__(self, model_dir, *, device="cuda"):
        self.model_dir = Path(model_dir).resolve()
        self.device = device
        self.model = self.tokenizer = None
        self.file_hashes = {}

    def validate_inputs(self, target_sequence, *, length_aa=15, count=5, top_k=3, seed=42):
        if not isinstance(target_sequence, str) or not target_sequence or set(target_sequence)-STANDARD_AA:
            raise _error("Target must be one explicitly selected, standard-amino-acid sequence.")
        if any(type(x) is not int for x in (length_aa,count,top_k,seed)) or not 1<=length_aa<=100 or not 1<=count<=500 or not 1<=top_k<=33 or not 0<=seed<=2**32-501:
            raise _error("Invalid length/count/top-k/seed or excessive sample budget.")
        for name in ("config.json","vocab.txt","tokenizer_config.json","special_tokens_map.json","pytorch_model.bin"):
            if not (self.model_dir/name).is_file():
                raise _error(f"Local model file missing: {name}", "model.weights_missing")
        config = json.loads((self.model_dir/'config.json').read_text(encoding='utf-8'))
        if len(target_sequence)+length_aa+2 > config['max_position_embeddings']:
            raise _error("Target plus peptide and special tokens exceeds model limit; select a scientifically justified region explicitly.")

    def prepare(self):
        if self.model is not None:
            return
        os.environ.update(HF_HUB_OFFLINE="1",TRANSFORMERS_OFFLINE="1",HF_DATASETS_OFFLINE="1")
        import torch
        from transformers import AutoTokenizer, AutoModelForMaskedLM
        if self.device == "cuda" and not torch.cuda.is_available():
            raise _error("CUDA is unavailable; no implicit CPU fallback.","resource.unavailable")
        self.file_hashes={p.name:_sha(p) for p in self.model_dir.iterdir() if p.is_file()}
        try:
            self.tokenizer=AutoTokenizer.from_pretrained(str(self.model_dir),local_files_only=True,trust_remote_code=False)
            self.model=AutoModelForMaskedLM.from_pretrained(str(self.model_dir),local_files_only=True,
                trust_remote_code=False,weights_only=True).eval().to(self.device)
        except Exception as exc:
            raise _error(f"Local PepMLM load failed: {exc}","model.load_failed") from exc

    def _sample(self, target, length, top_k, seed):
        import torch
        torch.manual_seed(seed)
        if self.device == "cuda": torch.cuda.manual_seed_all(seed)
        tokens=self.tokenizer(target+self.tokenizer.mask_token*length,return_tensors='pt').to(self.device)
        positions=(tokens['input_ids'][0]==self.tokenizer.mask_token_id).nonzero().flatten()
        if len(positions)!=length or tokens['input_ids'].shape[1]!=len(target)+length+2:
            raise _error("Tokenizer length or mask alignment differs from upstream convention.")
        with torch.inference_mode():
            logits=self.model(**tokens).logits[0,positions]
            values,ids=logits.topk(top_k,dim=-1)
            selected=torch.distributions.Categorical(logits=values).sample()
            raw_ids=ids.gather(-1,selected[:,None]).squeeze(-1)
            sequence=self.tokenizer.decode(raw_ids,skip_special_tokens=True).replace(' ','')
            raw={'token_ids':raw_ids.tolist(),'top_k_ids':ids.tolist(),'top_k_logits':values.tolist(),'sequence':sequence}
            if len(sequence)!=length or set(sequence)-STANDARD_AA:
                return {**raw,'status':'invalid_output','pseudo_perplexity':None}
            full=self.tokenizer(target+sequence,return_tensors='pt').to(self.device)
            losses=[]
            # Upstream loop PPL avoids the length-sized batch's GPU memory use.
            for position in range(len(target)+1,len(target)+length+1):
                masked=full['input_ids'].clone();masked[0,position]=self.tokenizer.mask_token_id
                labels=torch.full_like(masked,-100);labels[0,position]=full['input_ids'][0,position]
                loss=self.model(input_ids=masked,attention_mask=full['attention_mask'],labels=labels).loss
                losses.append(float(loss))
        ppl=math.exp(sum(losses)/length)
        if not math.isfinite(ppl): raise _error("Nonfinite native PPL output.","external.execution_failed")
        return {**raw,'status':'generated','pseudo_perplexity':ppl}

    def generate(self, *, target_sequence, target_version, output_dir, project_mode,
                 input_status, length_aa=15,count=5,top_k=3,seed=42,round_id="round_001"):
        self.validate_inputs(target_sequence,length_aa=length_aa,count=count,top_k=top_k,seed=seed)
        if project_mode not in ('method_demo','research') or not isinstance(target_version,str) or not target_version:
            raise _error("An explicit project mode and target version are required.")
        if project_mode=='research' and input_status!='ready':
            raise _error("Research target has not been frozen and confirmed ready.")
        self.prepare()
        import torch
        output=Path(output_dir);output.mkdir(parents=True,exist_ok=True)
        config={'project_mode':project_mode,'input_status':input_status,'target_version':target_version,
                'target_sha256':hashlib.sha256(target_sequence.encode()).hexdigest(),
                'length_aa':length_aa,'count':count,'top_k':top_k,'seed':seed,'round_id':round_id,
                'source_revision':SOURCE_REVISION,'file_hashes':self.file_hashes,'device':self.device,
                'torch_version':torch.__version__}
        fingerprint=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()
        with RunDirectoryLock(output):
            frozen=output/'generation_config.json'
            if frozen.exists() and json.loads(frozen.read_text(encoding='utf-8'))!={**config,'signature':fingerprint}:
                raise _error("Generation checkpoint belongs to a different input/model/configuration.")
            atomic_write_json(frozen,{**config,'signature':fingerprint})
            registry=CandidateRegistry();results=[];executed=0;start=time.monotonic()
            if self.device=='cuda': torch.cuda.reset_peak_memory_stats()
            for index in range(count):
                path=output/f'sample_{index:05d}.json'
                if path.exists():
                    row=json.loads(path.read_text(encoding='utf-8'))
                    if row.get('signature')!=fingerprint or row.get('index')!=index:
                        raise _error("Invalid sample checkpoint.","artifact.invalid")
                    checksum=row.pop('content_sha256',None)
                    if checksum!=hashlib.sha256(json.dumps(row,sort_keys=True).encode()).hexdigest():
                        raise _error("Sample checkpoint content changed.","artifact.invalid")
                    row['content_sha256']=checksum
                else:
                    try: row=self._sample(target_sequence,length_aa,top_k,seed+index)
                    except torch.cuda.OutOfMemoryError as exc:
                        atomic_write_json(output/'failure.json',{'index':index,'error':'CUDA out of memory','batch_size':1})
                        raise _error("OOM at batch size one; a suitable external device or explicit input review is required.","resource.unavailable") from exc
                    row.update(signature=fingerprint,index=index,seed=seed+index)
                    row['content_sha256']=hashlib.sha256(json.dumps(row,sort_keys=True).encode()).hexdigest()
                    atomic_write_json(path,row);executed+=1
                results.append(row)
                if row['status']=='generated':
                    candidate=registry.add_candidate(row['sequence'],created_round=round_id).candidate
                    registry.add_generation_event(candidate['candidate_id'],generator='PepMLM-650M',
                        source_revision=SOURCE_REVISION,target_version=target_version,
                        weights_sha256=self.file_hashes['pytorch_model.bin'],seed=seed+index,
                        parameters=config,raw_output=row,native_score=row['pseudo_perplexity'],
                        native_score_name='binder pseudo-perplexity (upstream single-mask loop)',
                        event_id=f'event_{fingerprint[:24]}_{index}')
            # Registry is derived from immutable per-sample checkpoints, not a resume marker.
            if not (output/'candidates').exists():
                registry.write_jsonl(output/'candidates')
            else:
                for name,expected in (('candidates.jsonl',list(registry.candidates.values())),
                                      ('generation_events.jsonl',registry.generation_events),
                                      ('candidate_sources.jsonl',[])):
                    actual=[json.loads(line) for line in (output/'candidates'/name).read_text(encoding='utf-8').splitlines()]
                    canonical=lambda values:sorted(json.dumps(x,sort_keys=True) for x in values)
                    if canonical(actual)!=canonical(expected):
                        raise _error("Derived candidate artifacts changed; preserve evidence and export to a fresh directory.","artifact.invalid")
            report={'signature':fingerprint,'project_mode':project_mode,'sample_count':len(results),
                    'generated_count':sum(r['status']=='generated' for r in results),
                    'unique_candidate_count':len(registry.candidates),'executed_samples':executed,
                    'elapsed_seconds':time.monotonic()-start,'inference_verified':any(r['status']=='generated' for r in results),
                    'peak_cuda_memory_bytes':torch.cuda.max_memory_allocated() if self.device=='cuda' else None}
            atomic_write_json(output/'last_execution.json',report)
            return report
