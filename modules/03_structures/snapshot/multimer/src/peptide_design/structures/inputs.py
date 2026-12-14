"""Validate full alpha5/beta1/peptide inputs and reuse receptor-only MSAs."""
import hashlib
import re

from peptide_design.candidates import candidate_id_for_identity


def validate_job_record(job):
    if not re.fullmatch(r'[A-Za-z0-9_-]+', job['job_label']):
        raise ValueError('Unsafe job label')
    chains = job['chains']
    if [(c['chain_id'], c['role']) for c in chains] != [('A', 'a5_ecto'), ('B', 'b1_ecto'), ('C', 'peptide')]:
        raise ValueError('Expected alpha5, beta1, peptide in recorded A/B/C order')
    if [len(c['sequence']) for c in chains] != [954, 708, 15]:
        raise ValueError('Full frozen receptor input may not be shortened')
    if job['chemical_form'] != 'free_N_free_C_linear_all_L_reduced':
        raise ValueError('FASTA backend does not represent requested chemistry')
    for chain in chains:
        if set(chain['sequence'])-set('ACDEFGHIKLMNPQRSTVWY'):
            raise ValueError('Unsupported sequence alphabet')
        if hashlib.sha256(chain['sequence'].encode()).hexdigest() != chain['sequence_sha256']:
            raise ValueError('Chain sequence checksum mismatch')
    expected = candidate_id_for_identity(chains[2]['sequence'])
    if job['candidate_id'] != expected or job['identity_hash'] != expected[4:]:
        raise ValueError('Peptide chemical identity mismatch')
    if job['sequence'] != chains[2]['sequence'] or job['total_residues'] != 1677:
        raise ValueError('Job sequence or residue count mismatch')
    return True


def combine_receptor_msa(receptor_a3m, receptor_sequences, peptide):
    """Append a single-sequence peptide without requerying either receptor.

    Preserve receptor paired and unpaired rows. All receptor-only rows receive
    peptide gaps; one full query and one peptide-only row carry peptide sequence.
    Lowercase A3M insertions do not count as aligned columns.
    """
    lines = [line.strip() for line in receptor_a3m.splitlines() if line.strip()]
    lengths = [len(s) for s in receptor_sequences]
    if len(lengths) != 2 or len(lines) < 3:
        raise ValueError('Expected a serialized two-chain receptor A3M')
    if lines[0] != '#'+','.join(map(str, lengths))+'\t1,1':
        raise ValueError('Receptor MSA chain lengths/cardinality mismatch')
    if lines[2] != ''.join(receptor_sequences):
        raise ValueError('Receptor MSA query sequence mismatch')
    if not peptide or set(peptide)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Invalid peptide sequence')
    output = ['#'+','.join(map(str, lengths+[len(peptide)]))+'\t1,1,1']
    for index, line in enumerate(lines[1:], 1):
        if line.startswith('>'):
            output.append(line+'\tpeptide' if index == 1 else line)
        else:
            if sum(not c.islower() for c in line) != sum(lengths):
                raise ValueError('Malformed aligned receptor MSA row')
            output.append(line+(peptide if index == 2 else '-'*len(peptide)))
    output.extend(['>peptide_single_sequence', '-'*sum(lengths)+peptide])
    return '\n'.join(output)+'\n'


def subunit_peptide_msa(receptor_msa, receptor_sequence, peptide):
    lines=[s.strip() for s in receptor_msa.replace('\x00','').splitlines() if s.strip()]
    if len(lines)<2 or not lines[0].startswith('>') or lines[1]!=receptor_sequence:
        raise ValueError('Unpaired receptor MSA query mismatch')
    output=[f'#{len(receptor_sequence)},{len(peptide)}\t1,1',
            '>receptor\tpeptide',receptor_sequence+peptide]
    for line in lines:
        if line.startswith('>'):
            output.append(line)
        else:
            if sum(not c.islower() for c in line)!=len(receptor_sequence):
                raise ValueError('Receptor MSA row has wrong aligned width')
            output.append(line+'-'*len(peptide))
    output.extend(['>peptide_single_sequence','-'*len(receptor_sequence)+peptide])
    return '\n'.join(output)+'\n'


def serialize_unpaired_chains(msas, sequences):
    if len(msas)!=len(sequences) or not sequences:
        raise ValueError('One MSA per chain is required')
    lengths=[len(s) for s in sequences]
    output=['#'+','.join(map(str,lengths))+'\t'+','.join('1' for _ in sequences),
            '>'+ '\t'.join(f'query_{i}' for i in range(len(sequences))), ''.join(sequences)]
    for index,(msa,seq) in enumerate(zip(msas,sequences)):
        lines=[line.strip() for line in msa.replace('\x00','').splitlines() if line.strip()]
        if len(lines)<2 or lines[1]!=seq or not lines[0].startswith('>'):
            raise ValueError('Chain MSA query mismatch')
        for line in lines:
            if line.startswith('>'):output.append(line)
            else:
                if sum(not c.islower() for c in line)!=len(seq):raise ValueError('MSA aligned width mismatch')
                output.append('-'*sum(lengths[:index])+line+'-'*sum(lengths[index+1:]))
    return '\n'.join(output)+'\n'


def trim_msa_to_declared_prefix(msa, length):
    """Create an explicitly declared prefix construct; never used as full input."""
    output=[]
    for line in msa.replace('\x00','').splitlines():
        if not line.strip():continue
        if line.startswith('>'):
            output.append(line);continue
        count=0;trimmed=[]
        for char in line.strip():
            trimmed.append(char)
            if not char.islower():count+=1
            if count==length:break
        if count!=length:raise ValueError('MSA row shorter than declared construct')
        output.append(''.join(trimmed))
    return '\n'.join(output)+'\n'
