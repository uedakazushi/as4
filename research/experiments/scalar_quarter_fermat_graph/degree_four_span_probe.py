import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'code'))
(ROOT/'work').mkdir(exist_ok=True)
import sympy as s
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
a,b,c,d=Y
cases=[('oneA',[1,0,0,1,1,1]),('twoOpen00',[1,1,0,0,1,0]),('twoOpen11',[1,1,0,1,1,1]),('three111',[1,1,1,1,1,1]),('badD',[0,0,0,1,0,0])];records=[]
for name,(A,B,C,D,E,F) in cases:
 start=time.monotonic();data=reconstruct([a*b+A*c*d,a*c+B*b*d+D*c*d,a*d+C*b*c+E*b*d+F*c*d,b*b,c*c,d*d],bordered=False);ring=data['polynomial_ring'];ss=ring.from_expr(data['SS_Pfaffian']);v=data['symbols'];uniq={}
 for ix in combinations(range(12),8):
  pp=data['pfaffian_function'](ix)
  if pp:pp=pp.monic();uniq[tuple(pp.terms())]=pp
 source=list(uniq.values());target=[ss*x for x in ring.gens];mons=sorted({mon for p in source+target for mon in p});mi={mon:j for j,mon in enumerate(mons)}
 def matrix(ps):return DomainMatrix({j:{mi[mon]:co for mon,co in p.items()} for j,p in enumerate(ps)},(len(ps),len(mons)),s.QQ)
 S=matrix(source);T=matrix(target);rr,piv=S.rref();rank=len(piv);R=rr.extract(range(rank),range(len(mons)));res=T-T.extract(range(len(v)),piv).matmul(R)
 ns=res.transpose().nullspace().transpose().to_Matrix();linears=[]
 for col in range(ns.cols):linears.append(str(sum(ns[j,col]*v[j] for j in range(len(v)))))
 record={'name':name,'source_count':len(source),'degree4_monomials':len(mons),'source_rank':rank,'PS_linear_necessary_dimension':ns.cols,'necessary_linear_forms':linears,'seconds':time.monotonic()-start};records.append(record);print(record,flush=True)
 open(ROOT/'work/experimental_PSS_linear_span_probe.json','w').write(json.dumps(records,indent=2)+'\n')
