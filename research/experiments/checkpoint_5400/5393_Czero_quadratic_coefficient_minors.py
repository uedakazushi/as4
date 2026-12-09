from pathlib import Path
import json,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5391_Hroot_Czero_rankone.json'));old=fmpq_mpoly_ctx.get(tuple(s['variables']));f,p,I,H,y=old.gens();z=old.constant(0)
def clear(q):
 if not q:return q
 n=max(ex[2]for ex in q.monoms());out=z
 for ex,a in q.to_dict().items():ee=list(ex);ee[3]+=n-ee[2];ee[2]=0;out+=old.from_dict({tuple(ee):a})
 return out
Q=[clear(fmpq_mpoly(q,old))for q in s['sources'][:15]];Q=[q for q in Q if q];extra=4*f*f*H*H-4*f*f*H*y+4*f*p*H**3+4*f*p+p*p*H**4-p*p*H**3*y+16*H**4-8*H**3*y+8*H;Q.append(extra)
c=fmpq_mpoly_ctx.get(('H','y'));HH,yy=c.gens();zero=c.constant(0);one=c.constant(1);mons=[(2,0),(1,1),(0,2),(0,0)];M=[]
for q in Q:
 assert all(ex[:2]in mons and ex[2]==0 for ex in q.monoms());row=[]
 for key in mons:row.append(c.from_dict({ex[3:]:a for ex,a in q.to_dict().items()if ex[:2]==key}))
 M.append(row)
def det4(rows):return sum(((-1)**sum(perm[a]>perm[b]for a in range(4)for b in range(a+1,4))*rows[0][perm[0]]*rows[1][perm[1]]*rows[2][perm[2]]*rows[3][perm[3]]for perm in itertools.permutations(range(4))),zero)
dets=[];records=[]
for ids in itertools.combinations(range(len(M)),4):
 d=det4([M[k]for k in ids])
 if d:dets.append(d);records.append(list(ids))
g=zero
for d in dets:g=g.gcd(d)
print('NONZERO_4MINORS',len(dets),'gcd',g.factor(),flush=True)
for ids,d in list(zip(records,dets))[:6]:print('DET',ids,d.factor(),flush=True)
Path('work/5393_Czero_quadratic_coefficient_minors.json').write_text(json.dumps({'variables':c.names(),'matrix':[[str(q)for q in row]for row in M],'minor_rowsets':records,'minors':list(map(str,dets)),'common_factor':str(g)},indent=2)+'\n')
