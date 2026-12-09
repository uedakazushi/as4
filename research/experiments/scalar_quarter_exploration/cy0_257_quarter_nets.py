import sys,json
from pathlib import Path
sys.path.insert(0,str(Path('code').resolve()))
import sympy as s
from itertools import combinations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
C=[s.kronecker_product(K[i],K[j])-s.kronecker_product(K[j],K[i]) for i,j in combinations(range(6),2)]
a,b,c,d=Y
cases={'factor_inside':[a*a,a*b,a*c],'factor_outside':[a*b,a*c,a*d],'veronese':[a*a,a*b,b*b],'triangle':[a*b,a*c,b*c],'path':[a*b,b*c,c*d],'square_path':[a*a,a*b,b*c],'one_syzygy':[a*a,a*b,c*c],'one_syzygy_external':[a*b,a*c,d*d],'fat_net':[a*a,a*b,b*b+a*c],'twisted_cubic':[a*c-b*b,a*d-b*c,b*d-c*c]}
reports=[]
for name,qs in cases.items():
 U=list(map(tensor_quad,qs));AA=[s.kronecker_product(U[i],U[j])-s.kronecker_product(U[j],U[i]) for i,j in combinations(range(3),2)]
 mix=[s.kronecker_product(q,k)-s.kronecker_product(k,q) for q in U for k in K];basis=s.Matrix.hstack(*(AA+mix+C))
 mat=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(36)]);ns=mat.nullspace()
 if not ns:rec={'name':name,'dimension':0}
 else:
  N=s.Matrix.hstack(*ns);variables=s.symbols('t:'+str(len(ns)));w=(basis*N*s.Matrix(variables)).applyfunc(s.expand);F=s.Matrix(16,16,list(w))
  rec={'name':name,'dimension':len(ns),'SS_image_dimension':N[:3,:].rank(),'basis_coordinates':[list(map(str,v)) for v in ns]}
  # These ranks are generic only. No specialization classification follows from them.
  rec['generic_flat_rank']=F.rank();rec['generic_top_rank']=s.Matrix(4,64,list(w)).rank()
 reports.append(rec);print({k:v for k,v in rec.items() if k!='basis_coordinates'},flush=True)
Path('work/257_quarter_nets.json').write_text(json.dumps(reports,indent=2)+'\n')
