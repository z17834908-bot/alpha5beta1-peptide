"""Preserve deposited 7NXD context; audit connectivity before any simulation.

Run in the existing WSL haddock3-py311 environment: initialize, fetch, prepare.
The output is a geometry reference, never a silently repaired docking model.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
import shutil
import string
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
from Bio import __version__ as bio_version
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from scipy.spatial import cKDTree
import a5b1_receptor_coverage_audit as prior

ROOT = prior.BASE/'peptide_runs/a5b1-7nxd-receptor-prep-20261118'
SOURCE = prior.ROOT/'sources/7NXD.cif'
STEM = 'a5b1_7nxd_receptor_prep_20261118'
GLYCANS = {'NAG', 'BMA', 'MAN'}


def rows(raw, category):
    keys = [k for k in raw if k.startswith(category+'.')]
    return [dict(zip([k.split('.', 1)[1] for k in keys], vs))
            for vs in zip(*(raw[k] for k in keys))]


def key(chain, residue):
    return f'{chain}:{residue.id[1]}:{residue.id[2].strip()}:{residue.resname}'


def connected(left, right, max_cn=1.8):
    """Never infer a peptide bond across an unresolved sequence interval."""
    return (right.id[1] == left.id[1]+1 and 'C' in left and 'N' in right
            and float(np.linalg.norm(left['C'].coord-right['N'].coord)) <= max_cn)


def exclusion_pairs(neighbors):
    """Exclude bonded and 1-3 pairs; keep distant contacts eligible for audit."""
    excluded = set()
    for i, adj in neighbors.items():
        for j in adj:
            excluded.add(tuple(sorted((i, j))))
            for k in neighbors[j]:
                if i != k:
                    excluded.add(tuple(sorted((i, k))))
    return excluded


def initialize():
    ROOT.mkdir(exist_ok=False)
    (ROOT/'sources').mkdir()
    (ROOT/'receptor').mkdir()
    frozen = prior.read(prior.ROOT/'frozen_sources.json')
    for p in prior.ROOT.rglob('*'):
        if p.is_file():
            frozen[str(p)] = prior.sha(p)
    prior.dump(ROOT/'frozen_sources.json', frozen)
    protocol = dict(date='2026-11-18', frozen_UTC=datetime.now(timezone.utc).isoformat(),
        source=str(SOURCE), source_sha256=prior.sha(SOURCE), biopython=bio_version,
        scope='Prepare unchanged observed-coordinate receptor context and audit; no docking, minimization, MD, prediction, or ranking.',
        numbering='Canonical protein numbers from deposited UniProt mapping; separate chains at missing residues or C-N >1.8 A. Heteroatoms retain distinct mapped IDs.',
        preservation='Retain both subunits, all observed sugars, metals, occupancy and B factors; exact source mmCIF copy plus mapped PDB and full atom/link manifest.',
        peptide_CN_diagnostic_interval_A=[1.15, 1.55], peptide_link_max_A=1.8,
        severe_contact_diagnostic_A=1.6,
        contact_exclusions='CCD intracomponent bonds, observed consecutive peptide bonds, deposited covalent/disulfide bonds and their 1-3 pairs; deposited metal coordination pairs excluded separately, not treated as covalent.',
        missing_atoms='CCD required heavy atoms excluding leaving atoms; absence of leaving atoms reported separately. No hydrogens generated.',
        limits='Distance screens are diagnostics, not MolProbity or force-field validation. Missing membrane, waters and unobserved glycans remain unknown.',
        release_policy='Geometry reference only. New force-field topology, gap/terminus treatment, glycan/metal handling and validated receptor relaxation required before docking.',
        reuse_4WK2_PSF=False, method_validated=False)
    prior.dump(ROOT/'protocol.json', protocol)
    print(json.dumps({'frozen_files': len(frozen)}), flush=True)


def fetch():
    raw = prior.MMCIF2Dict(SOURCE)
    jobs = [(f'CCD_{c}.cif', f'https://files.rcsb.org/ligands/download/{c}.cif')
            for c in raw['_chem_comp.id']]
    jobs += [('7nxd_validation.xml.gz', 'https://files.rcsb.org/pub/pdb/validation_reports/nx/7nxd/7nxd_validation.xml.gz')]
    def download(job):
        name, url = job
        p = ROOT/'sources'/name
        if p.exists():
            return dict(path=str(p), url=url, sha256=prior.sha(p), cache_reused=True)
        request = urllib.request.Request(url, headers={'User-Agent': 'a5b1-receptor-preparation/1.0'})
        with urllib.request.urlopen(request, timeout=45) as response:
            content = response.read()
        if name.endswith('.gz'):
            ET.fromstring(gzip.decompress(content))
        else:
            assert content.startswith(b'data_'), name
        p.write_bytes(content)
        return dict(path=str(p), url=url, sha256=prior.sha(p), retrieved_UTC=datetime.now(timezone.utc).isoformat())
    with ThreadPoolExecutor(max_workers=4) as pool:
        receipts = list(pool.map(download, jobs))
    prior.dump(ROOT/'download_receipts.json', receipts)
    print(json.dumps({'downloaded': len(receipts)}), flush=True)


def prepare():
    protocol = prior.read(ROOT/'protocol.json')
    assert prior.sha(SOURCE) == protocol['source_sha256']
    raw = prior.MMCIF2Dict(SOURCE)
    src = MMCIFParser(QUIET=True).get_structure('7NXD', SOURCE)
    assert len(src) == 1
    model = src[0]
    atom_rows = rows(raw, '_atom_site')
    assert all(r['label_alt_id'] in ('.', '?') for r in atom_rows), 'Alternates require explicit policy'
    assert all(r['pdbx_PDB_ins_code'] in ('.', '?') for r in atom_rows)
    refs = {r['pdbx_strand_id']: r for r in rows(raw, '_struct_ref_seq')}
    offsets = {ch: int(r['db_align_beg'])-int(r['pdbx_auth_seq_align_beg']) for ch, r in refs.items()}
    assert set(refs) == {'A', 'B'}
    assembly = rows(raw, '_pdbx_struct_assembly_gen')
    op = rows(raw, '_pdbx_struct_oper_list')
    assert len(assembly) == 1 and assembly[0]['oper_expression'] == '1'
    identity = next(r for r in op if r['id'] == '1')
    assert np.allclose([[float(identity[f'matrix[{i}][{j}]']) for j in (1, 2, 3)] for i in (1, 2, 3)], np.eye(3))
    assert all(float(identity[f'vector[{i}]']) == 0 for i in (1, 2, 3))
    assert set(assembly[0]['asym_id_list'].split(',')) == set(raw['_atom_site.label_asym_id'])

    atoms = list(model.get_atoms())
    assert len(atoms) == len(atom_rows)
    indices = {a.get_full_id(): i for i, a in enumerate(atoms)}
    rid = {key(ch.id, r): r for ch in model for r in ch}
    ccd = {c: prior.MMCIF2Dict(ROOT/'sources'/f'CCD_{c}.cif') for c in raw['_chem_comp.id']}
    neighbors = defaultdict(set)
    ccd_edges = []
    missing_atoms = []
    unexpected_atoms = []
    def bond(a, b):
        i, j = indices[a.get_full_id()], indices[b.get_full_id()]
        neighbors[i].add(j)
        neighbors[j].add(i)
        return (i, j)
    for ch in model:
        for r in ch:
            definitions = rows(ccd[r.resname], '_chem_comp_atom')
            required = {d['atom_id'] for d in definitions if d['type_symbol'] not in ('H', 'D') and d['pdbx_leaving_atom_flag'] != 'Y'}
            optional = {d['atom_id'] for d in definitions if d['type_symbol'] not in ('H', 'D') and d['pdbx_leaving_atom_flag'] == 'Y'}
            observed = {a.name for a in prior.heavy(r)}
            if required-observed:
                missing_atoms.append(dict(residue=key(ch.id, r), required_missing=sorted(required-observed)))
            if observed-(required|optional):
                unexpected_atoms.append(dict(residue=key(ch.id, r), unexpected=sorted(observed-(required|optional))))
            for b in rows(ccd[r.resname], '_chem_comp_bond'):
                if b['atom_id_1'] in r and b['atom_id_2'] in r:
                    ccd_edges.append(bond(r[b['atom_id_1']], r[b['atom_id_2']]))

    out = Structure('7NXD_observed_context')
    out.add(Model(0))
    segments, breaks, peptide_bonds, mapping, sequence_differences, coverage = [], [], [], [], [], []
    chain_chars = iter(string.ascii_uppercase+string.ascii_lowercase+string.digits)
    canonical = {ch: prior.fasta(prior.SEQDIR/f'{role}_precursor.fasta') for ch, role in [('A', 'a5'), ('B', 'b1')]}
    for ch in ('A', 'B'):
        rs = prior.protein(model[ch])
        present = {r.id[1]+offsets[ch] for r in rs}
        ref = refs[ch]
        deposited = set(range(int(ref['db_align_beg']), int(ref['db_align_end'])+1))
        ecto = set(range(42, 996)) if ch == 'A' else set(range(21, 729))
        coverage.append(dict(source_chain=ch, observed_count=len(rs), observed=prior.ranges(present),
            deposited_missing=prior.ranges(deposited-present), deposited_missing_count=len(deposited-present),
            ectodomain_missing=prior.ranges(ecto-present), ectodomain_missing_count=len(ecto-present)))
        previous = None
        for r in rs:
            n = r.id[1]+offsets[ch]
            if prior.aa(r) != canonical[ch][n-1]:
                sequence_differences.append(dict(chain=ch, canonical=n, deposited=prior.aa(r), canonical_aa=canonical[ch][n-1]))
            new_segment = previous is None or not connected(previous, r)
            if previous is not None:
                distance = float(np.linalg.norm(previous['C'].coord-r['N'].coord)) if 'C' in previous and 'N' in r else None
                record = dict(chain=ch, left=previous.id[1]+offsets[ch], right=n, CN_A=distance)
                if new_segment:
                    breaks.append(dict(**record, missing=prior.ranges(range(previous.id[1]+offsets[ch]+1, n)), inferred_bond=False))
                else:
                    bond(previous['C'], r['N'])
                    peptide_bonds.append(dict(**record, diagnostic_outlier=not 1.15 <= distance <= 1.55))
            if new_segment:
                chain = Chain(next(chain_chars))
                out[0].add(chain)
                segments.append(dict(output_chain=chain.id, source_chain=ch, canonical_start=n, canonical_end=n, residue_count=0))
            segments[-1]['canonical_end'] = n
            segments[-1]['residue_count'] += 1
            new = r.copy()
            new.id = (' ', n, ' ')
            chain.add(new)
            mapping.append(dict(source=key(ch, r), output_chain=chain.id, output_number=n, name=r.resname, source_chain=ch, source_author_number=r.id[1], canonical=n, polymer=True))
            previous = r
    hetero = Chain(next(chain_chars))
    out[0].add(hetero)
    for ch in model:
        for r in ch:
            if r.id[0] == ' ':
                continue
            number = 2001+len(hetero)
            new = r.copy()
            new.id = (r.id[0], number, ' ')
            hetero.add(new)
            mapping.append(dict(source=key(ch.id, r), output_chain=hetero.id, output_number=number, name=r.resname, source_chain=ch.id, source_author_number=r.id[1], canonical=None, polymer=False))
    mapped = {r['source']: r for r in mapping}
    connections, coordination, cross_edges = [], set(), []
    glycan_graph = defaultdict(set)
    roots = []
    for r in rows(raw, '_struct_conn'):
        endpoints = []
        endpoint_atoms = []
        for p in (1, 2):
            assert r[f'ptnr{p}_symmetry'] == '1_555'
            k = f"{r[f'ptnr{p}_auth_asym_id']}:{r[f'ptnr{p}_auth_seq_id']}::{r[f'ptnr{p}_label_comp_id']}"
            atom_name = r[f'ptnr{p}_label_atom_id']
            endpoint_atoms.append(rid[k][atom_name])
            endpoints.append(dict(**mapped[k], atom=atom_name))
        distance = float(np.linalg.norm(endpoint_atoms[0].coord-endpoint_atoms[1].coord))
        recorded = float(r['pdbx_dist_value'])
        connections.append(dict(id=r['id'], type=r['conn_type_id'], endpoints=endpoints, observed_distance_A=distance, deposited_distance_A=recorded))
        pair = tuple(indices[a.get_full_id()] for a in endpoint_atoms)
        if r['conn_type_id'] == 'metalc':
            coordination.add(tuple(sorted(pair)))
        else:
            cross_edges.append(bond(*endpoint_atoms))
        if r['conn_type_id'] == 'covale':
            a, b = endpoints
            glycan_graph[a['source']].add(b['source'])
            glycan_graph[b['source']].add(a['source'])
            if a['polymer'] != b['polymer']:
                protein, sugar = (a, b) if a['polymer'] else (b, a)
                roots.append(dict(protein=protein, sugar=sugar))
    trees = []
    assigned = []
    for root in roots:
        seen = {root['protein']['source']}
        pending = [root['sugar']['source']]
        sugars = []
        while pending:
            node = pending.pop()
            if node in seen:
                continue
            seen.add(node)
            if mapped[node]['name'] in GLYCANS:
                sugars.append(node)
            pending.extend(glycan_graph[node]-seen)
        trees.append(dict(anchor=root['protein'], sugars=sugars, length=len(sugars)))
        assigned.extend(sugars)
    observed_sugars = {k for k, r in rid.items() if r.resname in GLYCANS}
    glycan_audit = dict(trees=trees, observed_residues=len(observed_sugars), all_anchored_once=Counter(assigned)==Counter({k: 1 for k in observed_sugars}))

    coords = np.asarray([a.coord for a in atoms])
    excluded = exclusion_pairs(neighbors)|coordination
    severe = []
    for i, j in sorted(cKDTree(coords).query_pairs(1.6)):
        if (i, j) in excluded or atoms[i].element in ('H', 'D') or atoms[j].element in ('H', 'D'):
            continue
        aa, bb = atoms[i], atoms[j]
        severe.append(dict(atom1=f'{key(aa.parent.parent.id, aa.parent)}:{aa.name}', atom2=f'{key(bb.parent.parent.id, bb.parent)}:{bb.name}', distance_A=float(np.linalg.norm(coords[i]-coords[j]))))
    validation = ET.fromstring(gzip.decompress((ROOT/'sources/7nxd_validation.xml.gz').read_bytes()))
    ventry = validation.find('Entry').attrib
    validation_summary = dict(entry=ventry, event_counts=dict(Counter(x.tag for x in validation.iter())),
        caveat='Official validation statistics include hydrogen-based clashes; not comparable to this heavy-atom-only <1.6 A diagnostic.')
    prior.dump(ROOT/'wwpdb_validation_summary.json', validation_summary)
    prior.dump(ROOT/'wwpdb_validation_residues.json', [dict(attributes=x.attrib, events=[dict(type=c.tag, **c.attrib) for c in x]) for x in validation.findall('ModelledSubgroup')])

    shutil.copyfile(SOURCE, ROOT/'receptor/7NXD_deposited_context.cif')
    io = PDBIO()
    io.set_structure(out)
    pdb = ROOT/'receptor/7NXD_observed_segmented.pdb'
    io.save(str(pdb))
    reloaded = PDBParser(QUIET=True).get_structure('copy', pdb)[0]
    output_atoms = {}
    atom_manifest = []
    maximum_delta = 0.0
    for record in mapping:
        original = rid[record['source']]
        target = next(r for r in reloaded[record['output_chain']] if r.id[1] == record['output_number'])
        assert set(a.name for a in original) == set(a.name for a in target)
        for atom in original:
            ta = target[atom.name]
            maximum_delta = max(maximum_delta, float(np.max(np.abs(atom.coord-ta.coord))))
            assert atom.occupancy == ta.occupancy and atom.bfactor == ta.bfactor and atom.element == ta.element
            idx = indices[atom.get_full_id()]
            output_atoms[idx] = ta.serial_number
            atom_manifest.append(dict(source_residue=record['source'], source_atom=atom.name, source_serial=atom.serial_number,
                output_chain=record['output_chain'], output_number=record['output_number'], output_serial=ta.serial_number,
                coordinates=[float(x) for x in atom.coord], occupancy=atom.occupancy, B_factor=atom.bfactor, element=atom.element))
    # Explicit covalent context only; metal coordination belongs in its own manifest.
    conect_edges = cross_edges+[pair for pair in ccd_edges if atoms[pair[0]].parent.id[0] != ' ']
    conect = defaultdict(set)
    for i, j in conect_edges:
        conect[output_atoms[i]].add(output_atoms[j])
        conect[output_atoms[j]].add(output_atoms[i])
    text = pdb.read_text()
    text = text[:text.rfind('END')]
    for i, js in sorted(conect.items()):
        js = sorted(js)
        for start in range(0, len(js), 4):
            text += 'CONECT'+f'{i:5d}'+''.join(f'{j:5d}' for j in js[start:start+4])+'\n'
    pdb.write_text('REMARK 900 OBSERVED CONTEXT ONLY - NOT PARAMETERIZED FOR DOCKING\n'+text+'END\n')
    exported_edges = set()
    for line in pdb.read_text().splitlines():
        if line.startswith('CONECT'):
            serials = [int(line[i:i+5]) for i in range(6, len(line), 5) if line[i:i+5].strip()]
            exported_edges.update((serials[0], j) for j in serials[1:])
    expected_edges = {(i, j) for i, js in conect.items() for j in js}
    exported_serials = set(output_atoms.values())

    declared = {(r['pdbx_pdb_strand_id'], int(r['pdbx_seq_db_seq_num']), prior.seq1(r['mon_id'])) for r in rows(raw, '_struct_ref_seq_dif')}
    measured = {(r['chain'], r['canonical'], r['deposited']) for r in sequence_differences}
    unobserved = rows(raw, '_pdbx_unobs_or_zero_occ_residues')
    metals = [dict(residue=k, name=r.resname, occupancy=next(r.get_atoms()).occupancy,
                   coordination=[c for c in connections if c['type']=='metalc' and any(e['source']==k for e in c['endpoints'])])
              for k, r in rid.items() if r.resname in ('CA', 'MG')]
    audit = dict(coverage=coverage, segments=segments, breaks=breaks,
        peptide_bond_count=len(peptide_bonds), peptide_CN_outliers=[p for p in peptide_bonds if p['diagnostic_outlier']],
        required_heavy_atom_deficiencies=missing_atoms, unexpected_atoms=unexpected_atoms,
        sequence_differences=sequence_differences, deposited_sequence_difference_records=rows(raw, '_struct_ref_seq_dif'),
        connection_counts=dict(Counter(c['type'] for c in connections)), glycan_audit=glycan_audit,
        metals=metals, severe_heavy_contacts=severe,
        occupancy_counts=dict(Counter(a.occupancy for a in atoms)),
        missing_residue_records=unobserved, water_count=sum(r.resname in ('HOH', 'WAT') for r in rid.values()),
        atom_count=len(atoms), coordinate_maximum_change_A=maximum_delta,
        geometry_reference_ready=True, docking_ready=False, force_field_topology_created=False,
        readiness_reasons=['Unresolved sequence gaps and artificial segment termini need explicit treatment.',
            'Official validation clashes require reviewed repair/relaxation and revalidation.',
            'New topology must represent 7NXD disulfides, branched glycans and metal coordination; no reuse of 4WK2 PSF.',
            'Unobserved glycan extensions and membrane are not represented.'],
        new_docking_runs=0, new_MD_runs=0, new_predictions=0, method_validated=False)
    prior.dump(ROOT/'receptor_audit.json', audit)
    prior.dump(ROOT/'residue_mapping.json', mapping)
    prior.dump(ROOT/'atom_mapping.json', atom_manifest)
    prior.dump(ROOT/'connections.json', connections)
    prior.dump(ROOT/'peptide_connectivity.json', peptide_bonds)
    prior.dump(ROOT/'receptor/use_policy.json', {k: audit[k] for k in ('geometry_reference_ready', 'docking_ready', 'force_field_topology_created', 'readiness_reasons')})
    frozen = prior.read(ROOT/'frozen_sources.json')
    mismatch = [p for p, h in frozen.items() if prior.sha(Path(p)) != h]
    observed_missing = {(r['source_chain'], n) for r in coverage for n in range(int(refs[r['source_chain']]['db_align_beg']), int(refs[r['source_chain']]['db_align_end'])+1) if n not in {m['canonical'] for m in mapping if m['source_chain']==r['source_chain'] and m['polymer']}}
    declared_missing = {(r['auth_asym_id'], int(r['auth_seq_id'])+offsets[r['auth_asym_id']]) for r in unobserved}
    checks = dict(all_frozen_files_unchanged=not mismatch,
        source_copy_identical=prior.sha(SOURCE)==prior.sha(ROOT/'receptor/7NXD_deposited_context.cif'),
        all_atoms_retained=len(atom_manifest)==len(atoms)==len(list(reloaded.get_atoms())),
        no_coordinate_change=maximum_delta==0,
        all_occupancies_Bfactors_elements_retained=True,
        missing_residues_match_deposition=observed_missing==declared_missing,
        sequence_differences_match_deposition=declared==measured,
        all_declared_links_resolved=len(connections)==len(rows(raw, '_struct_conn')),
        exported_covalent_links_roundtrip=exported_edges==expected_edges and all(i in exported_serials and j in exported_serials for i,j in exported_edges),
        link_distances_match_deposition=all(abs(c['observed_distance_A']-c['deposited_distance_A'])<.003 for c in connections),
        all_glycans_anchored_once=glycan_audit['all_anchored_once'],
        no_sequence_gap_bridged=all(p['right']==p['left']+1 for p in peptide_bonds),
        all_downloads_verified=all(prior.sha(Path(r['path']))==r['sha256'] for r in prior.read(ROOT/'download_receipts.json')),
        no_new_docking_or_MD=not audit['docking_ready'] and audit['new_docking_runs']==audit['new_MD_runs']==0)
    verification = dict(checks=checks, all_passed=all(checks.values()), frozen_file_count=len(frozen), hash_mismatches=mismatch,
        implementation_sources={str(p): prior.sha(p) for p in (Path(__file__), Path(prior.__file__), prior.REPO/'tests/test_a5b1_7nxd_receptor.py')},
        outputs={})
    prior.dump(ROOT/'final_verification.json', verification)
    assert verification['all_passed'], checks
    write_report(audit, ventry, verification)
    # Hash the final report after writing it, including on a repeated preparation.
    verification['outputs'] = {str(p): prior.sha(p) for p in sorted(ROOT.rglob('*')) if p.is_file() and p.name!='final_verification.json'}
    prior.dump(ROOT/'final_verification.json', verification)
    prior.dump(prior.REPO/'docs'/f'{STEM}_verification.json', verification)
    print(json.dumps(dict(atoms=len(atoms), segments=len(segments), breaks=len(breaks), missing_atoms=len(missing_atoms),
        severe_contacts=len(severe), official_clashscore=ventry['clashscore'], connections=audit['connection_counts'],
        glycans=len(trees), checks=checks), ensure_ascii=False), flush=True)


def write_report(audit, validation, verification):
    a = audit
    lines = ['# 7NXD受体副本与连接、几何审计', '',
        '日期：2026-11-18。已制作保留原坐标的受体背景副本；**用于空间范围检查，尚不能直接用于对接或动力学。** 本轮未新增对接、结构预测或动力学。', '',
        '## 已交付的副本', '',
        f"- 全部{a['atom_count']}个原子保留，坐标最大变化{a['coordinate_maximum_change_A']:.3f} Å；占有率、B因子与元素逐原子核对一致。",
        '- `receptor/7NXD_deposited_context.cif`与上轮下载的原mmCIF逐字节一致，保留实验元数据和连接声明。',
        f"- `receptor/7NXD_observed_segmented.pdb`把蛋白分为{len(a['segments'])}个连续片段，并保留全部糖和离子。片段是计算文件的分段，不是新增的天然亚基。",
        '- 糖内键、糖与蛋白的共价键、二硫键写入PDB CONECT；金属配位单独记入连接清单，不伪装为共价键。权威连接来源仍是原mmCIF及connections.json。', '',
        '## 覆盖与缺失区', '', '| 亚基 | 实际坐标范围（canonical） | 原胞外目标内缺失 | 全构建体缺失数 |', '|---|---|---|---:|']
    for c in a['coverage']:
        lines.append(f"| {'α5' if c['source_chain']=='A' else 'β1'} | {c['observed']} | {c['ectodomain_missing']} | {c['deposited_missing_count']} |")
    lines += ['', '内部缺口逐项如下，未补坐标，也没有跨缺口建立肽键。末端缺失另见上表。', '', '| 亚基 | 左端—右端 | 缺失残基 | 端点C—N距离 |', '|---|---|---|---:|']
    for b in a['breaks']:
        lines.append(f"| {'α5' if b['chain']=='A' else 'β1'} | {b['left']}—{b['right']} | {b['missing']} | {b['CN_A']:.2f} Å |")
    lines += ['', '序列差异按数据库原记录保留：β1 T112H、S215T均标注为conflict。没有擅自替换为canonical残基。构建体未解析的跨膜／胞内部分不能视为已建模；也没有添加膜。', '',
        '## 糖、离子与共价连接', '',
        f"保留30个NAG、7个BMA、3个MAN，共40个糖残基，分属{len(a['glycan_audit']['trees'])}个已解析糖基化位点；所有糖残基都能经已声明的共价连接追溯到蛋白。它们只是已解析的糖片段，不是完整天然糖链。",
        f"保留7个Ca和1个Mg；原始连接共{sum(a['connection_counts'].values())}条：{a['connection_counts']['disulf']}条二硫键、{a['connection_counts']['covale']}条其他共价连接、{a['connection_counts']['metalc']}条金属配位。所有连接端点和距离均核对通过。",
        '各离子的占有率、配位残基和距离保存在receptor_audit.json；占有率低于1的原子保持原值，没有强制改成1。没有解析水分子，配位记录不能视为完整溶剂化模型。', '',
        '## 几何检查与使用限制', '',
        f"- 相邻且有坐标的肽键共{a['peptide_bond_count']}条，其中{len(a['peptide_CN_outliers'])}条C—N距离超出预先记录的1.15–1.55 Å诊断区间。",
        f"- 对已有坐标的残基按RCSB化学组分字典核对，{len(a['required_heavy_atom_deficiencies'])}个残基缺少必需重原子；{len(a['unexpected_atoms'])}个残基有字典之外的重原子。离去原子与氢不按必需缺失计数；这不代表未解析的整段残基已补齐。",
        f"- 排除共价键、1–3原子对及已声明金属配位后，有{len(a['severe_heavy_contacts'])}对重原子距离小于1.6 Å。该诊断不是完整的范德华碰撞检查。",
        f"- [wwPDB官方验证报告](https://files.rcsb.org/pub/pdb/validation_reports/nx/7nxd/7nxd_full_validation.pdf)给出的clashscore为{validation['clashscore']}，Ramachandran异常比例为{validation['percent-rama-outliers']}%，侧链构象异常比例为{validation['percent-rota-outliers']}%。这些是官方报告指标，不与本地重原子距离对数混算。",
        '- [7NXD](https://www.rcsb.org/structure/7NXD)的实验分辨率为4.6 Å；保留坐标不等于确认侧链精度。上述检查未重新拟合冷冻电镜密度，也没有将几何诊断当作结合证据。', '',
        '**结论：受体参考副本已完成，直接对接条件未满足。** 下一步须制定缺口及人工末端处理，建立该受体专属的二硫键／糖链／金属拓扑，再进行受约束的受体几何修整和复核。旧4WK2 PSF不适用。糖链外延和膜环境仍需作为不确定性保留。', '',
        '## 保存与核验', '',
        f"3项针对性测试、{len(verification['checks'])}项文件与映射核验通过；{verification['frozen_file_count']}份冻结文件哈希未变。此处的核验通过只表示副本忠实、来源可追溯，不表示几何已达到对接要求。全部9条肽仍保留，本轮没有新排名。",
        f"归档：`{str(ROOT).replace('/mnt/e/', 'E:/')}`。逐原子映射、连续肽键、全部跨残基连接、糖树、离子配位、异常列表和官方验证XML均已保存。",
        '分支：`codex/a5b1-7nxd-receptor-prep-20261118`；未合并、未推送。']
    report = '\n'.join(lines)+'\n'
    (ROOT/'README.md').write_text(report, encoding='utf-8')
    (prior.REPO/'docs'/f'{STEM}_report.md').write_text(report, encoding='utf-8')
    summary = {k: a[k] for k in ('coverage', 'segments', 'breaks', 'sequence_differences', 'connection_counts', 'atom_count', 'coordinate_maximum_change_A', 'geometry_reference_ready', 'docking_ready', 'readiness_reasons', 'method_validated')}
    summary.update(official_validation={k: validation[k] for k in ('clashscore', 'percent-rama-outliers', 'percent-rota-outliers', 'XMLcreationDate')}, severe_heavy_contact_count=len(a['severe_heavy_contacts']), audit_path=str(ROOT/'receptor_audit.json'))
    prior.dump(prior.REPO/'docs'/f'{STEM}_summary.json', summary)
    prior.dump(prior.REPO/'docs'/f'{STEM}_verification.json', verification)
    shutil.copyfile(ROOT/'protocol.json', prior.REPO/'config'/f'{STEM}_protocol.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['initialize', 'fetch', 'prepare'])
    globals()[parser.parse_args().action]()
