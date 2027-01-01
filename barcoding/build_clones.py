"""Count annotated cell types per clone in the barcoded hematopoietic progenitors of GSE140802.

python -B barcoding/build_clones.py RAW
RAW holds GSM4185642_stateFate_inVitro_metadata.txt.gz and ..._clone_matrix.mtx.gz from
the NCBI Gene Expression Omnibus. The released table makes this step optional.
"""
from pathlib import Path
import gzip
import hashlib
import sys
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
PREFIX = 'GSM4185642_stateFate_inVitro_'
SHA = {'metadata.txt.gz': 'd98f67d01aa5d9aa3f8000466d6bf19bdb0596ecdc3eb7ef896b6f6ff49b55a2', 'clone_matrix.mtx.gz': '3ec9c54e9b1b53697f2a247609014c903e6670cc28a5cf0d8016810a101a7148'}


def source(raw, name):
    path = raw/(PREFIX+name)
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA[name]:
        raise ValueError('Unexpected file '+path.name)
    return path


if __name__ == '__main__':
    raw = Path(sys.argv[1])
    m = pd.read_csv(source(raw, 'metadata.txt.gz'), sep='\t')
    c = coo_matrix(mmread(gzip.open(source(raw, 'clone_matrix.mtx.gz'))))
    assert c.shape[0] == len(m) and (c.data == 1).all() and len(np.unique(c.row)) == len(c.row)
    d = m.iloc[c.row].assign(clone=c.col)
    d = d.rename(columns={'Time point': 'day', 'Cell type annotation': 'type', 'Starting population': 'population'})
    d['population'] = d.population.map({'Lin-Kit+Sca1+': 'LSK', 'Lin-Kit+Sca1-': 'LK'})
    # A barcode found in both starting populations stays one clone, which can only lower the minima.
    d['population'] = d.groupby('clone').population.transform(lambda v: v.iloc[0] if v.nunique() == 1 else 'both')
    t = d.groupby(['clone', 'population', 'day', 'type']).size().rename('cells').reset_index()
    t['day'] = t.day.astype(int)
    t.to_csv(HERE/'clones.csv.gz', index=False)
    print(len(d), 'cells in', d.clone.nunique(), 'clones;', d.groupby('day').clone.nunique().to_dict())
