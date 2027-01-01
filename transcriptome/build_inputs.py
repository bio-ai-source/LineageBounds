"""Aggregate the Packer et al. single-cell matrix by lineage annotation (GSE126954).

Usage: python -B transcriptome/build_inputs.py RAW_DIRECTORY
RAW_DIRECTORY holds the three GEO files and the two Gene Ontology files named below.
The released extracts in transcriptome/inputs make this step optional.
"""
from pathlib import Path
import gzip, hashlib, sys
import numpy as np, pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
OUT = HERE/'inputs'
SHA = {
    'cell_annotation.csv.gz': '9e4b1e7ca80b903bb06f0cc764790dd9845b91e923b38d6a47ca1b31b4fe30e9',
    'gene_annotation.csv.gz': 'c258ebe332000f14b47937ee5eabd59463fb3b4759fce4c87a1bbe75f2396ef5',
    'gene_by_cell_count_matrix.txt.gz': '84bef5c0e6a7f0f00cd240617dcf1c2ca9f0b2a6fcada91292ce172410eb902e',
    # Gene Ontology release files (current.geneontology.org), annotation of 2026-05-21.
    'wb.gaf.gz': 'bda92f6642cc68a16e485ba32eb5890320855895185b9cbcd448f52cf698fed2',
    'go-basic.obo': 'b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc',
}


def source(raw, name):
    path = raw/name
    with path.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != SHA[name]:
            raise ValueError('Unexpected release of '+name)
    return path


def matrix(raw):
    cells = pd.read_csv(source(raw, 'cell_annotation.csv.gz'), low_memory=False)
    genes = pd.read_csv(source(raw, 'gene_annotation.csv.gz'))
    keep = (cells.passed_initial_QC_or_later_whitelisted & cells.lineage.notna()).to_numpy()
    labels, code = np.unique(cells.lineage[keep].to_numpy(dtype=str), return_inverse=True)
    of = np.full(len(cells), -1)
    of[np.flatnonzero(keep)] = code
    shape = (len(genes), len(labels))
    size = shape[0]*shape[1]
    total = np.zeros(size, np.int64)
    detected = np.zeros(size, np.int32)
    umi = np.zeros(len(cells), np.int64)
    seen = 0
    with gzip.open(source(raw, 'gene_by_cell_count_matrix.txt.gz')) as f:
        f.readline()
        nr, nc, nnz = map(int, f.readline().split())
        assert (nr, nc) == (len(genes), len(cells))
        while block := f.read(48*1024*1024):
            block += f.readline()
            t = np.fromstring(block, dtype=np.int32, sep=' ').reshape(-1, 3)
            seen += len(t)
            umi += np.bincount(t[:, 1]-1, weights=t[:, 2], minlength=nc).astype(np.int64)
            lab = of[t[:, 1]-1]
            use = (lab >= 0) & (t[:, 2] > 0)
            key = (t[use, 0]-1).astype(np.int64)*shape[1]+lab[use]
            total += np.bincount(key, weights=t[use, 2], minlength=size).astype(np.int64)
            detected += np.bincount(key, minlength=size).astype(np.int32)
    assert seen == nnz
    U, D = sparse.csr_matrix(total.reshape(shape)), sparse.csr_matrix(detected.reshape(shape))
    assert (U.indices == D.indices).all() and (U.indptr == D.indptr).all()
    time = cells[keep].groupby('lineage')['embryo.time'].mean().reindex(labels).to_numpy()
    np.savez_compressed(
        OUT/'lineage_counts.npz', umi=U.data.astype(np.int32), detected=D.data.astype(np.int16),
        indices=U.indices.astype(np.int16), indptr=U.indptr.astype(np.int32), labels=labels,
        cells=np.bincount(code).astype(np.int32),
        depth=np.bincount(code, weights=umi[keep]).astype(np.int64), time=time,
        gene=genes.gene_short_name.to_numpy(dtype=str), gene_id=genes.id.to_numpy(dtype=str))
    print('Lineage matrix', shape, 'cells', keep.sum(), 'UMI', U.sum())
    return set(genes.id)


def ontology(raw, known):
    names, space, up, cur = {}, {}, {}, None
    active = False
    for line in source(raw, 'go-basic.obo').open(encoding='utf8'):
        line = line.rstrip('\n')
        if line.startswith('['):
            active = line == '[Term]'
        elif active and line.startswith('id: '):
            cur = line[4:]
            up[cur] = set()
        elif active and line.startswith('name: '):
            names[cur] = line[6:]
        elif active and line.startswith('namespace: '):
            space[cur] = line[11:]
        elif active and line.startswith('is_a: '):
            up[cur].add(line[6:16])
        elif active and line.startswith('relationship: part_of '):
            up[cur].add(line[22:32])
    memo = {}

    def ancestors(term):
        if term not in memo:
            memo[term] = {term}.union(*[ancestors(p) for p in up.get(term, ())])
        return memo[term]

    pairs = set()
    with gzip.open(source(raw, 'wb.gaf.gz'), 'rt') as f:
        for line in f:
            if line[0] == '!':
                continue
            a = line.split('\t')
            if a[8] != 'P' or 'NOT' in a[3] or a[6] == 'ND' or a[1] not in known or a[4] not in up:
                continue
            pairs.update((a[1], t) for t in ancestors(a[4]) if space.get(t) == 'biological_process')
    d = pd.DataFrame(sorted(pairs), columns=['gene_id', 'term'])
    d.to_csv(OUT/'go_process.csv.gz', index=False)
    terms = d.groupby('term').size().rename('genes').reset_index()
    terms['name'] = terms.term.map(names)
    terms.to_csv(OUT/'go_terms.csv', index=False)
    print('Gene Ontology', d.gene_id.nunique(), 'genes', len(terms), 'process terms')


if __name__ == '__main__':
    raw = Path(sys.argv[1]).resolve()
    OUT.mkdir(exist_ok=True)
    ontology(raw, matrix(raw))
