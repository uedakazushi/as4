import json,sympy as s,sys,time
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;out=[];start=time.monotonic()
for name,U in [('outside_z0',[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d]),('outside_z1',[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d+a*a]),('tangent_vertex',[a*a,a*c,a*d,b*b-c*c,b*b-d*d]),('tangent_midpoint',[a*a,a*(c-b),a*d,b*b-c*c,b*b-d*d]),('tangent_basepoint',[a*a,a*(c-b),a*(d-b),b*b-c*c,b*b-d*d]),('tangent_graph',[a*a,a*c,a*d,b*b-c*c,b*b-d*d+a*b])]:
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=M.nullspace();n=len(N);print(name,'KERNEL',n,flush=True);t=s.symbols('t:'+str(n));u=s.symbols('u:'+str(n));B=s.zeros(11)
 for v,(j,k)in zip(s.Matrix.hstack(*N)*s.Matrix(t),ij):B[j,k]=v;B[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C0=D*B*D;A=s.Matrix([C0[j,k]for j,k in ij]).jacobian(t);piv=list(DomainMatrix.from_Matrix(A.T).convert_to(s.QQ_I).rref()[1]);assert len(piv)==n;values=A[piv,:].inv()*s.Matrix(u);C=C0.subs(dict(zip(t,values)),simultaneous=True).applyfunc(s.expand);rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];pp=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print(name,'PF',len(pp),'H',[str(s.factor(v.as_expr()))for v in H],flush=True)
 def sf(p):return '+'.join('('+str(co)+')*'+('*'.join(str(v)+'^'+str(e)for v,e in zip(u,mon)if e)or'1')for mon,co in p.terms())or'0'
 Path('work/306_'+name+'_data.sing').write_text('LIB "primdec.lib";ring r=0,('+','.join(map(str,u))+'),dp;short=0;option(redSB);ideal I='+','.join(sf(p)for p in pp)+';ideal H='+','.join(sf(p)for p in H)+';print("DATA_READY");\n')
 out.append({'name':name,'U':list(map(str,U)),'kernel_dimension':n,'C':C.tolist(),'selected_coordinates':[ij[j]for j in piv],'pf_indices':indices,'pfaffians':[str(v.as_expr())for v in pp],'H':[str(v.as_expr())for v in H]})
Path('work/306_constant.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('DONE',time.monotonic()-start,flush=True)
