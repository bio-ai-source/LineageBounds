"""Decompose the lower bound into the cost of shared profiles and distinct founders."""
from analysis import Atlas, cost_matrix, gather, assignment, save, PRIMARY, np

from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lineagebounds import shared_gains
a=Atlas()
X,Y=a.calls(PRIMARY)
keep=X.any(axis=1)&Y.any(axis=1)
t=gather(Y[keep], a.link[a.read],len(a.x))
C=cost_matrix(X[keep],t)
relaxed=int(C.min(axis=0).sum())
# Counting argmin indices would depend on a tie-breaking convention.
full=assignment(C)
assert (relaxed,full,int(np.trace(C)))==(55520,104464,114688)
order=np.random.default_rng(659).permutation(len(C))
branch=a.x.branch.to_numpy(str)
assert shared_gains(X[keep],t[:,order])==full
assert shared_gains(X[keep],t[:,order],branch,branch[order])==110301
assert shared_gains([[1,0],[0,1]],[[1,0],[1,0]])==1
save([dict(genes=int(keep.sum()),families=len(C),reuse_allowed=relaxed,one_to_one=full,
           additional=full-relaxed,linked=int(np.trace(C)))],'relaxation')
