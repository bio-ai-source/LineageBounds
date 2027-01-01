"""Compare named founder outputs at the first two landmarks for ALR-1."""
from pathlib import Path
import pandas as pd, sys
from itertools import combinations
from math import comb
p=Path(__file__).resolve().parent
x=pd.read_csv(p.parent/'atlas/results/family_map.csv')
z=x[x.file.str.startswith('ALR-1_')].copy()
def select(f):
    b=z[z.file==f].copy()
    b['fraction']=b.positive/b['size']
    return b.drop(columns=['positive_names','file'])
a,b=sorted(z.file.unique())
d=select(a).merge(select(b),on=['branch','founder'],suffixes=('_RW10757','_SYS139'),how='outer')
m=d.query("call_RW10757==0 and call_SYS139==0 and size_RW10757>0 and size_SYS139>0").copy()
print(len(d),len(m))
print(m[m[['positive_RW10757','positive_SYS139']].gt(0).any(axis=1)].to_string(index=False))
print(m[['positive_RW10757','positive_SYS139']].sum())
for c in [0,0.5,0.75]:
  i=m.fraction_RW10757>c;j=m.fraction_SYS139>c
  print('greater than',c,i.sum(),j.sum(),(i&j).sum(),m.loc[i&j,'founder'].to_list())
path=p/'alr1_families.csv'
if '--write' in sys.argv:d.to_csv(path,index=False,float_format='%.13g')
else:pd.testing.assert_frame_equal(pd.read_csv(path),d,rtol=1e-10,atol=1e-11,check_dtype=False)
