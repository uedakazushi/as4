import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path.cwd()/'code'))
import sympy as s
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y
models={'curvilinear4':[a*c-b*b,a*d-b*c,b*d,c*c,c*d,d*d],'curvilinear31':[a*c-b*b,b*c,c*c,a*d,b*d,c*d],'curvilinear22':[b*b,d*d,a*c,a*d,b*c,b*d],'curvilinear211':[b*b,a*c,a*d,b*c,b*d,c*d],'noncurvilinear31':[b*b,b*c,c*c,a*d,b*d,c*d],'fat4_edim3':[b*b,b*c,b*d,c*c,c*d,d*d],'fat4_edim2_gor':[a*d-b*b,a*d-c*c,b*c,b*d,c*d,d*d],'fat4_edim2_nongor':[b*b,b*c,a*d-c*c,b*d,c*d,d*d],'four_simple':[a*b,a*c,a*d,b*c,b*d,c*d]}
reports=[]
for name,qs in models.items():
 start=time.monotonic();B=list(map(tensor_quad,qs))+[s.I*v for v in K];pairs=list(combinations(range(12),2));W=s.Matrix.hstack(*[s.kronecker_product(B[j],B[k])-s.kronecker_product(B[k],B[j])for j,k in pairs]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(66)]);R=M.applyfunc(s.re);dd=DomainMatrix.from_Matrix(R).convert_to(s.QQ);ker=dd.nullspace().to_Matrix().T;assert M*ker==s.zeros(256,ker.cols);z=s.symbols('v:'+str(ker.cols));C=s.zeros(12)
 for(j,k),v in zip(pairs,ker*s.Matrix(z)):C[j,k]=v;C[k,j]=-v
 def pf(ix):
  if not ix:return s.Integer(1)
  return s.expand(sum((-1)**(k+1)*C[ix[0],ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))))
 p=s.factor(pf(list(range(6))));print(name,'DIM',ker.cols,'PFAFFIAN',p,'SECONDS',round(time.monotonic()-start,2),flush=True)
 rec={'name':name,'quadrics':list(map(str,qs)),'kernel':[[str(v)for v in ker.row(j)]for j in range(66)],'pfaffian':str(p)};reports.append(rec);Path('work/593_finite_four_geometry.json').write_text(json.dumps(reports,indent=2)+'\n')
