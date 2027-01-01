"""Compare lineagebounds.py with the tables of all reporter profiles and with the HLH-2 design."""
from pathlib import Path
import json
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from lineagebounds import PartialRecord, branch_minimum, concentration, joint_curve, minimum_gains
sys.path.insert(0, str(ROOT/'atlas'))
from profiles import branch

fam = {k: v for k, v in pd.read_csv(ROOT/'atlas/results/family_map.csv').groupby('file')}
table = pd.read_csv(ROOT/'atlas/results/profiles.csv')
for r in table.itertuples():
    f = fam[r.file]
    rows = f[['size', 'positive', 'negative']].to_numpy().tolist()
    m = minimum_gains(r.n, r.R, rows)
    assert (m['sizes'], m['families'], m['contributing'], m['mixed']) == (r.H, r.G, r.L1, r.mixed_min)
    by = [(len(v), int((v.call != 0).sum()), v[['size', 'positive', 'negative']].to_numpy().tolist()) for _, v in f.groupby('branch')]
    assert branch_minimum(by) == r.branches_G
curves = pd.read_csv(ROOT/'comparison/results/frontiers.csv').query('view=="adjusted"')
for file, q in curves[curves.file.isin(fam)].groupby('file'):
    f = fam[file]
    got = joint_curve(len(f), int((f.call != 0).sum()), f[['size', 'positive', 'negative']].to_numpy().tolist())
    assert got == dict(zip(q.mixed, q.minimum))
epic = pd.read_csv(ROOT/'epic/epic_families.csv.gz').query('level==300 and cohort=="promoter"')
bound = pd.read_csv(ROOT/'epic/epic_bounds.csv').query('level==300 and view=="primary" and cohort=="promoter"').set_index('file')
for file, f in epic.groupby('file'):
    m = minimum_gains(len(f), int((f.x != 0).sum()), [(s, p, s-p) for s, p in zip(f['size'], f.positives)])
    assert (m['sizes'], m['families'], m['contributing']) == tuple(bound.loc[file, ['H', 'G', 'L1']])
# Budgets for complete embryos and the partially grouped HLH-2 record.
cases = pd.read_csv(ROOT/'comparison/results/protein.csv').query('view=="adjusted" and frame=="all"').set_index('file')
for file, need in [('HLH-2_SYS1049.csv', 198), ('LAG-1_SYS671.csv', 171)]:
    f, r = fam[file], cases.loc[file]
    record = PartialRecord(int(r.n), int(r.R), [], int(r.P), int(r.K))
    assert record.budget(f.positive.tolist()) == need == r.spec0
# Evidence for concentration with hidden founder states, compared with exact rational arithmetic.
epic['call'], epic['positive'], epic['negative'], epic['branch'] = epic.x, epic.positives, epic['size']-epic.positives, epic.founder.map(branch)
both = {**{('protein', k): v for k, v in fam.items()}, **{('promoter', k): v for k, v in epic.groupby('file')}}
exact = pd.read_csv(ROOT/'organization/concentration.csv').query('information=="anonymous"')
for r in exact.itertuples():
    f = both[r.panel, r.file]
    e, s = concentration(len(f), int((f.call != 0).sum()), f[['size', 'positive', 'negative']].to_numpy().tolist(), f.branch.tolist(), r.weight)
    assert abs(e/r.evidence-1) < 1e-9 and abs(s-r.deficit) < 1e-9
d = json.loads((ROOT/'examples/HLH-2.json').read_text())
mixed = [p for _, p, q in d['families'] if p and q]
rest = [p for _, p, q in d['families'] if p and not q]
limits = pd.read_csv(ROOT/'partial/hlh2_limits.csv').set_index('J')
for J in range(9, 25):
    record = PartialRecord(d['N'], d['R'], mixed, sum(rest), 45, J)
    r = limits.loc[J]
    assert (record.minimum_pairs(), record.budget(rest)) == (r.minimum_pairs, r.spec)
    assert (record.budget(cap=8) or -1) == r.cap8 and (record.budget(rest, errors=1) or -1) == r.spec1
record = PartialRecord(d['N'], d['R'], mixed, sum(rest), 45, 15)
design = pd.read_csv(ROOT/'partial/joint_designs.csv').query('J==15').set_index('k')
for k in (15, 30, 45):
    cut, size = record.test(k)
    assert cut == design.joint_critical[k] and abs(size-design.joint_size[k]) < 1e-12
    assert abs(record.power(rest, k)-design.joint_power[k]) < 1e-12
print('Module agrees with', len(table), 'protein and', len(epic.file.unique()), 'promoter profiles,', len(exact), 'concentration tests and the HLH-2 design')
