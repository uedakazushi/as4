import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
for name,file,parnames,pt in [('N3_b_000', 'full', '', {}), ('N3_b_010', 'full', '', {}), ('N3_b_100', 'full', '', {}), ('N3_b_110', 'full', '', {}), ('N3_d_000', 'full', '', {}), ('N3_d_001', 'full', '', {}), ('N3_d_010', 'full', '', {}), ('N3_d_011', 'full', '', {}), ('N3_d_110', 'full', '', {}), ('N3_c_010', 'full', '', {}), ('N3_c_011', 'full', '', {}), ('N3_c_000', 'full', '', {}), ('N3_c_001', 'full', '', {}), ('N3_c_100', 'full', '', {}), ('N3_c_101', 'full', '', {}), ('N3_cd_0_0_1', 'full', '', {}), ('N3_cd_0_0_0', 'full', '', {}), ('N3_cd_0_1_0', 'full', '', {})]:
 rec=json.loads(Path('work/327_'+name+'_'+file+'.json').read_text());pars=list(s.symbols(parnames,seq=True))if parnames else[];point={s.Symbol(k):v for k,v in pt.items()}
 C0=s.Matrix(rec['C']);n=len(rec['N']);z=s.symbols('z:'+str(n));u=s.symbols('xi:'+str(n));ij=list(combinations(range(11),2));A=s.Matrix([C0[j,k]for j,k in ij]).jacobian(z);piv=rec['kernel_pivot'];F=A[piv,:];print('REAL_COORD_MINOR',s.factor(F.det()),flush=True);T=F.inv().applyfunc(s.cancel);C=C0.subs(dict(zip(z,T*s.Matrix(u))),simultaneous=True).applyfunc(s.cancel).applyfunc(s.expand);vs=pars+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print('PF',name,len(P),'H_NONZERO',[j for j,h in enumerate(H)if h],flush=True)
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,mon)if e)or'1')for mon,co in v.terms())or'0'
 Path('work/327_'+name+'_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal H='+','.join(sf(h)for h in H)+';print("DATA_READY");\n')
 rec.update(real_coordinate_indices=[list(ij[j])for j in piv],real_coordinate_determinant=str(s.factor(F.det())),variable_transform=[[str(v)for v in row]for row in T.tolist()],Cr=[[str(v)for v in row]for row in C.tolist()],pf_indices=indices,pfaffians=[str(v.as_expr())for v in P],H=list(map(lambda v:str(v.as_expr()),H)));Path('work/327_'+name+'_pf.json').write_text(json.dumps(rec,indent=2)+'\n')
