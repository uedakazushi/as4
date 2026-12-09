import resource,time
resource.setrlimit(resource.RLIMIT_AS,(1024**3,1024**3))
exec(open('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read().split("print('G3 BUILT'")[0])
from sympy.polys.matrices.normalforms import smith_normal_decomp
from sympy.polys.matrices import DomainMatrix
P=s.QQ_I.poly_ring(u);factor=(u*(1+4*u**4))**4;raw=G3.to_Matrix().applyfunc(lambda q:s.cancel(factor*q));allowed=s.Poly(u*(1+4*u**4),u,domain=s.QQ_I);cleared=[];divs=[]
for row in raw.tolist():
 gg=s.Poly(0,u,domain=s.QQ_I)
 for value in row:gg=s.gcd(gg,s.Poly(value,u,domain=s.QQ_I))
 div=s.Poly(1,u,domain=s.QQ_I)
 while not gg.is_zero and gg.degree()>0:
  h=s.gcd(gg,allowed)
  if h.degree()<=0:break
  gg=gg.exquo(h);div*=h
 divs.append(div.as_expr());cleared.append([P.from_sympy(s.cancel(q/div.as_expr()))for q in row])
M=DomainMatrix.from_list(cleared,P);print('SMITH_START',M.shape,flush=True);start=time.monotonic();DD,UU,VV=smith_normal_decomp(M);print('SMITH_TIME',time.monotonic()-start,flush=True);assert UU*M*VV==DD
print('DIAGONALS',[str(DD.to_list()[j][j])for j in range(24)],flush=True)
from pathlib import Path
import json
out={'matrix':str(M.to_Matrix()),'row_divisors':list(map(str,divs)),'D':str(DD.to_Matrix()),'U':str(UU.to_Matrix()),'V':str(VV.to_Matrix())};Path('work/565_g3_smith.json').write_text(json.dumps(out,indent=2)+'\n')
