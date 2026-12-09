import sys,json
from pathlib import Path
sys.path.insert(0,str(Path('code').resolve()))
import sympy as s
from itertools import combinations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
C=[s.kronecker_product(K[i],K[j])-s.kronecker_product(K[j],K[i]) for i,j in combinations(range(6),2)]
a,b,c,d=Y
cases={'two_squares':[a*a,b*b],'square_product':[a*a,a*b],'common_linear':[a*b,a*c],'disjoint_products':[a*b,c*d],'rank3_rank1':[a*a+b*b+c*c,d*d],'generic_diagonal':[a*a+b*b+c*c+d*d,a*a+2*b*b+3*c*c+4*d*d],'double_double':[a*a+b*b,c*c+d*d],'common_tangent':[a*a,b*b+a*c],'rank3_pencil':[a*a+b*b,c*c],'jordan4':[a*d+b*c,b*d+c*c],'jordan31':[a*c+b*b+d*d,b*c]}
report=[]
for name,qs in cases.items():
 U=list(map(tensor_quad,qs));const=s.kronecker_product(U[0],U[1])-s.kronecker_product(U[1],U[0])
 mix=[s.kronecker_product(q,k)-s.kronecker_product(k,q) for q in U for k in K];basis=s.Matrix.hstack(*(mix+C))
 mat=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(27)]);rhs=-cyclic(const,s.I)
 try:sol,params=mat.gauss_jordan_solve(rhs)
 except ValueError:
  rec={'name':name,'consistent':False}
 else:
  particular=sol.subs({v:0 for v in params});w=(const+basis*particular).applyfunc(s.expand);F=s.Matrix(16,16,list(w));rec={'name':name,'consistent':True,'parameters':len(params),'particular_flat_rank':F.rank()}
 report.append(rec);print(rec,flush=True)
Path('work/256_quarter_pencils.json').write_text(json.dumps(report,indent=2)+'\n')
