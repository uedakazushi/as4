import sys,json,itertools,time,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));pairs=list(itertools.combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;c=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(c),pairs):B[i,j]=val;B[j,i]=-val
D=s.diag(*([1]*6+[-s.I]*6));C=D*B*D;units=[]
for v in c:
 vals=[q for q in C.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in vals)else s.S.One;assert all(s.im(q/unit)==0 for q in vals);units.append(unit)
C=C.subs({v:v/u for v,u in zip(c,units)},simultaneous=True).applyfunc(s.expand);assert all(s.im(q)==0 for q in C.subs(dict.fromkeys(c,1)))
a,b,cc,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*b,a*cc,a*d,b*cc,b*d,cc*d]),*K);weights=[]
for v,u in zip(c,units):
 F=Z*(B.diff(v)/u)*Z.T;ws=set()
 for k,q in enumerate(F):
  if q:
   word=[k//64,(k//16)%4,(k//4)%4,k%4];ws.add(tuple(word.count(j)for j in range(4)))
 assert len(ws)==1;weights.append(next(iter(ws)))
print('weights',weights,flush=True);rr,*_=ring(c,s.QQ);BB=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
start=time.monotonic();records=[];groups={};edgeweights=[tuple(int(k in e)for k in range(4))for e in itertools.combinations(range(4),2)]*2
for ix in itertools.combinations(range(12),8):
 P=pf(ix);weight=tuple(sum(edgeweights[k][j]for k in ix)for j in range(4));assert all(tuple(sum(m[k]*weights[k][j]for k in range(18))for j in range(4))==weight for m in P)
 rec={'indices':ix,'weight':weight,'pfaffian':str(P.as_expr()),'terms':len(P)};records.append(rec);groups[weight]=groups.get(weight,0)+1
 if len(P)<=8 and P:print('small',ix,'terms',len(P),'factor',s.factor(P.as_expr()),flush=True)
print('done',time.monotonic()-start,'groups',len(groups),'max_terms',max(r['terms']for r in records),flush=True)
Path('work/285_universal_squarefree_pf.json').write_text(json.dumps({'C':C.tolist(),'original_parameter_units':list(map(str,units)),'weights':weights,'pf8':records,'groups':{str(k):v for k,v in groups.items()}},indent=2,default=str)+'\n')
