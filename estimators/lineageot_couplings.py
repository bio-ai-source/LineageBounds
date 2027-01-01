"""Fit LineageOT 0.2.0 coupling to the masked lineage transcriptomes.

Founder transcriptomes, terminal transcriptomes and terminal family membership are the
inputs. The founder of each family is withheld. Needs a separate environment with
lineageot==0.2.0, POT, anndata and numpy. The fitted coupling is released in couplings.npz
under the package default setting (2,000 genes, 30 principal components, regularization 0.05,
uniform founder output).
"""
from pathlib import Path
import sys, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad
import lineageot

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'transcriptome'))
from transcriptome import Atlas


def main():
    a = Atlas()
    link = a.link[a.read]
    n, m = len(a.x), len(link)
    ix = [a.index[v] for v in a.x.annotation]
    iy = [a.index[v] for v in a.y.annotation.iloc[a.read]]
    counts = np.vstack([a.umi[:, ix].T, a.umi[:, iy].T]).astype(float)
    depth = np.r_[a.depth[ix], a.depth[iy]].astype(float)
    t1, t2 = float(a.time[ix].mean()), float(a.time[iy].mean())
    A = np.log1p(counts/depth[:, None]*1e4)
    A = A[:, (counts > 0).mean(0) >= .05]
    order = np.argsort(-A.var(0)/(A.mean(0)+1e-9), kind='stable')
    member = link[:, None] == np.arange(n)[None]
    member = member[:, member.any(0)]
    obs = pd.DataFrame({'time': [t1]*n+[t2]*m}, index=[f'c{i}' for i in range(n+m)])
    genes, dims, eps = 2000, 30, .05
    Z = A[:, order[:genes]]
    Z = Z-Z.mean(0)
    u, s, _ = np.linalg.svd(Z, full_matrices=False)
    data = ad.AnnData(X=(u*s)[:, :dims].copy(), obs=obs.copy())
    late = data[data.obs.time == t2].copy()
    late.obsm['X_clone'] = member
    mu = np.ones(n)
    tree = lineageot.fit_tree(late, t2, clones_key='X_clone', clone_times=[t1]*member.shape[1], method='clones')
    k = lineageot.fit_lineage_coupling(data, t1, t2, tree, marginal_1=mu/mu.sum(), marginal_2=np.ones(m)/m, epsilon=eps)
    k = np.asarray(k.X)
    k = k/k.sum(0, keepdims=True)
    hit = k[link, np.arange(m)].mean()
    print(genes, dims, 'uniform', eps, 'mass on true founder %.3f' % hit, flush=True)
    np.savez_compressed(HERE/'couplings.npz', founder=a.x.cell.to_numpy(str), endpoint=a.y.cell.to_numpy(str)[a.read],
                        **{'LineageOT default': k.astype(np.float32)})


if __name__ == '__main__':
    main()
