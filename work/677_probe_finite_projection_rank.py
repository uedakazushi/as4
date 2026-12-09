import json,sys,time
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
records=json.loads(Path('research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text());chosen=sys.argv[1];rec=next(r for r in records if r['name']==chosen);R,*v=ring('v:18',s.QQ)if False else ring(list(s.symbols('v:18')),s.QQ)
# Change the saved kernel basis by a rational RREF to avoid needlessly dense coordinates.
N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);pivot=N.T.rref()[1];N=N*N[list(pivot),:].inv();C=[[R.zero for _ in range(12)]for _ in range(12)]
for j,(a,b)in enumerate(combinations(range(12),2)):
 pol=sum((R.domain.from_sympy(N[j,k])*v[k]for k in range(18)),R.zero);C[a][b]=pol;C[b][a]=-pol
@lru_cache(None)
def pf(ids):
 if not ids:return R.one
 return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
p=pf(tuple(range(6)));gens={}
for ids in combinations(range(12),8):
 q=pf(ids)
 if q:q=q.monic();gens[tuple(q.terms())]=q
print('PFAFFIAN',p,flush=True)
frame_weights=[]
syms=s.symbols('a b c d');quad=[s.sympify(q,locals=dict(zip('abcd',syms)))for q in rec['quadrics']]
for q in quad:
 mm=s.Poly(q,*syms).monoms();assert len(mm)==1;frame_weights.append(mm[0])
frame_weights +=[tuple(int(i==a)+int(i==b)for i in range(4))for a,b in combinations(range(4),2)]
cp=list(combinations(range(12),2));weights=[]
for k in range(18):
 ww={tuple(x+y for x,y in zip(frame_weights[cp[j][0]],frame_weights[cp[j][1]]))for j in range(66)if N[j,k]};assert len(ww)==1;weights.append(next(iter(ww)))
Path('work/677_'+chosen+'_weights.json').write_text(json.dumps(weights))
print('WEIGHTS',weights,flush=True)
print('MODEL',chosen,'P_TERMS',len(p),'GENERATORS',len(gens),'TERMS',sum(len(q)for q in gens.values()),flush=True)
for char in (1009,0):
 path=Path(f'work/677_{chosen}_{char}.sing');path.write_text('ring r='+str(char)+',('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(q).replace('**','^')for q in gens.values())+',h*('+str(p).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/677_'+chosen+'_'+str(char)+'_basis.txt",string(G));print("COMPLETED");quit;\n')
