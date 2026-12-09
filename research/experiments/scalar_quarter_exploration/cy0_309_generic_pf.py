import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
rec=json.load(open('work/309_l_bc_nonzero_generic.json'));r=s.symbols('r');C0=s.Matrix(rec['C']);u=s.symbols('u:4');ij=list(combinations(range(11),2));A=s.Matrix([C0[j,k]for j,k in ij]).jacobian(u);piv=list(DomainMatrix.from_Matrix(A.T).convert_to(s.QQ_I.frac_field(r)).rref()[1]);det=s.factor(A[piv,:].det());print('COORDINATE_MINOR',det,flush=True);v=s.symbols('v:4');values=A[piv,:].inv()*s.Matrix(v);C=C0.subs(dict(zip(u,values)),simultaneous=True).applyfunc(s.cancel);rr,*_=ring([r,*v],s.QQ);CC=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print('PF_COUNT',len(P),'H',[str(q.as_expr())for q in H],flush=True);print('UNIQUE_PF',list(set(str(q.as_expr())for q in P)),flush=True)
def sf(p):return '+'.join('('+str(co)+')*'+('*'.join(str(q)+'^'+str(e)for q,e in zip([r,*v],mon)if e)or'1')for mon,co in p.terms())or'0'
Path('work/309_generic_data.sing').write_text('LIB "primdec.lib";ring r0=0,(r,v0,v1,v2,v3),dp;short=0;option(redSB);ideal I='+','.join(sf(q)for q in P)+';ideal H='+','.join(sf(q)for q in H)+';print("DATA_READY");\n')
rec.update(Cr=[[str(q)for q in row]for row in C.tolist()],selected_coordinates=[ij[j]for j in piv],coordinate_minor=str(det),coordinate_matrix=[[str(q)for q in row]for row in A[piv,:].tolist()],pf_indices=indices,pfaffians=[str(q.as_expr())for q in P],H=[str(q.as_expr())for q in H]);Path('work/309_generic_pf.json').write_text(json.dumps(rec,indent=2)+'\n')
