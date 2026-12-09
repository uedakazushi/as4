import sympy as s,json,time
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
start=time.monotonic();out=[]
for rec in json.load(open('work/296_planar_conic_kernels.json')):
 name=rec['name'];B=s.Matrix(rec['B']);t=s.symbols('t:14');u=s.symbols('u:14');D=s.diag(*([1]*5+[-s.I]*6));C0=D*B*D;ij=list(combinations(range(11),2));A=s.Matrix([C0[j,k]for j,k in ij]).jacobian(t);piv=list(DomainMatrix.from_Matrix(A.T).convert_to(s.QQ_I).rref()[1]);assert len(piv)==14;values=A[piv,:].inv()*s.Matrix(u);C=C0.subs(dict(zip(t,values)),simultaneous=True).applyfunc(s.expand);assert all(s.im(v)==0 for v in C.subs(dict(zip(u,range(1,15)))))
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];pp=[pf(ix).primitive()[1]for ix in indices];r=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((r[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print(name,'PF',len(pp),'H',[str(s.factor(q.as_expr()))for q in H],flush=True)
 def sf(p):return '+'.join('('+str(c)+')*'+('*'.join(str(v)+'^'+str(e)for v,e in zip(u,m)if e)or'1')for m,c in p.terms())or'0'
 script='LIB "primdec.lib";ring r=0,('+','.join(map(str,u))+'),dp;short=0;option(redSB);ideal I='+','.join(sf(p)for p in pp)+';ideal H='+','.join(sf(p)for p in H)+';print("DATA_READY");\n';Path('work/296_'+name+'_data.sing').write_text(script)
 out.append({'name':name,'selected_coordinates':[ij[j]for j in piv],'coordinate_inverse':list(map(str,values)),'C':C.tolist(),'pf_indices':indices,'pfaffians':list(map(lambda p:str(p.as_expr()),pp)),'H':list(map(lambda p:str(p.as_expr()),H))})
Path('work/296_conic_pf.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('DONE',time.monotonic()-start,flush=True)
