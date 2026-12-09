from pathlib import Path
prefix=Path('work/3172_fraction_free_generic_planes.py').read_text().split(';active=set(')[0];exec(compile(prefix+'\n','native_sources','exec'))
from collections import Counter
col={}
for i,p in enumerate(rows):
 for m in set(tuple(map(int,m[:12]))for m in p.monoms()):col.setdefault(m,[]).append(i)
print('COLUMN_SUPPORT_HISTOGRAM',sorted(Counter(map(len,col.values())).items()))
print('SINGLETON_ROWS',sorted(set(v[0]for v in col.values()if len(v)==1)))
for i in sorted(set(v[0]for v in col.values()if len(v)==1)):
 singleton={m for m,v in col.items()if v==[i]};print('SINGLETON_TARGET_HITS',i,[len(singleton&set(tuple(map(int,m[:12]))for m in t.monoms()))for t in targets])
active=set(range(len(rows)));peeled=[]
while True:
 choices=[(next(iter(v)),m)for m,vs in col.items()if len(v:=set(vs)&active)==1]
 if not choices:break
 i,m=choices[0];active.remove(i);peeled.append(i)
print('PEELING',peeled,'remaining',len(active))
