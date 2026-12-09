import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
rec=json.loads(Path('work/342_m2_hankel_chart.json').read_text());lam=s.Symbol('lam');N=s.Matrix(rec['N']);z=s.symbols('z:6');vv=N.T*s.Matrix(z);T=s.zeros(11)
for v,(j,k)in zip(vv[:6],combinations(range(4),2)):T[j,k]=v;T[k,j]=-v
for j in range(4):
 for k in range(6):T[j,5+k]=vv[6+6*j+k];T[5+k,j]=-T[j,5+k]
for v,(j,k)in zip(vv[30:45],combinations(range(6),2)):T[5+j,5+k]=v;T[5+k,5+j]=-v
T[4,7]=1;T[7,4]=-1;phase=s.diag(*([1]*5+[-s.I]*6));C=(s.I*phase*T*phase).applyfunc(s.expand);vs=[lam]+list(z);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
P=[pf(tuple([0,1,2,3,j,k])).primitive()[1]for j,k in combinations([5,6,8,9,10],2)];H=pf((0,1,2,3)).primitive()[1];disc=rr.from_expr(z[1]**2-4*z[0]*z[2]);print('P',len(P),'H',H.as_expr(),flush=True)
def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,mon)if e)or'1')for mon,co in v.terms())or'0'
Path('work/342_m2_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';poly H='+sf(H)+';poly D='+sf(disc)+';print("DATA_READY");\n')
rec.update(C=[[str(v)for v in row]for row in C.tolist()],pfaffians=[str(v.as_expr())for v in P],H=str(H.as_expr()),discriminant=str(disc.as_expr()));Path('work/342_m2_pf.json').write_text(json.dumps(rec,indent=2)+'\n')
Path('work/342_m2_saturate.sing').write_text('< "work/342_m2_data.sing";ideal G=std(I);print("GB");print(G);print("HMOD");print(reduce(H,G));ideal S=sat(I,ideal(H*D*(lam-1)*(lam+1)));print("SAT");print(std(S));quit;\n')
