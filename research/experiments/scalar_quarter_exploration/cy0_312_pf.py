import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
l=s.symbols('l');ij=list(combinations(range(11),2))
for name in ['x1_e0','x1_e1','x1_one','x1_two','x0_delta_w0','x0_delta_w1','x0_zero_one','x0_zero_two']:
 rec=json.load(open('work/311_'+name+'.json'));C0=s.Matrix(rec['C']);n=len(rec['N']);z=s.symbols('z:'+str(n));A=s.Matrix([C0[j,k]for j,k in ij]).jacobian(z);piv=list(DomainMatrix.from_Matrix(A.T).convert_to(s.QQ_I.frac_field(l)).rref()[1]);det=s.factor(A[piv,:].det());print(name,'COORD_MINOR',det,flush=True);u=s.symbols('u:'+str(n));values=A[piv,:].inv()*s.Matrix(u);C=C0.subs(dict(zip(z,values)),simultaneous=True).applyfunc(s.cancel);den=s.factor(s.lcm([s.denom(v)for v in C]));C=(den*C).applyfunc(s.cancel);print('COMMON_DEN',den,flush=True);vs=([l]if name.startswith('x1_e')else[])+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print('PF',len(P),'H',[str(s.factor(h.as_expr()))for h in H],flush=True)
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,mon)if e)or'1')for mon,co in v.terms())or'0'
 Path('work/312_'+name+'_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal H='+','.join(sf(h)for h in H)+';print("DATA_READY");\n')
 rec.update(Cr=[[str(v)for v in row]for row in C.tolist()],coordinate_matrix=[[str(v)for v in row]for row in A[piv,:].tolist()],selected_coordinates=[ij[j]for j in piv],coordinate_determinant=str(det),common_denominator=str(den),pf_indices=indices,pfaffians=[str(v.as_expr())for v in P],H=[str(h.as_expr())for h in H]);Path('work/312_'+name+'_pf.json').write_text(json.dumps(rec,indent=2)+'\n')
