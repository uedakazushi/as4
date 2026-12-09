import itertools,json,sys,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();v,yy,eta=s.symbols('v yy eta',real=True);literal=json.loads(Path('work/2828_rational_weak_surface.json').read_text());values=[s.cancel(s.sympify(co,locals={'s':yy*v,'y':yy}))for co in literal['u']];xx=s.cancel(s.sympify(literal['x'],locals={'s':yy*v,'y':yy}));x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({x:xx,y:yy,u:1,w:0})for co in row]for row in chart['polynomial_kernel']]);weights=[5,3,4,1,2,3,5,2,3,3,4,1];K=s.QQ.frac_field(v,eta);C=[[K.zero for j in range(12)]for i in range(12)]
def descend(expr):
 num,den=s.cancel(expr).as_numer_denom();pn=s.Poly(num,v,yy,domain=s.QQ);pd=s.Poly(den,v,yy,domain=s.QQ)
 if pn.is_zero:return K.zero
 rn={j%3 for(i,j),co in pn.terms()};rd={j%3 for(i,j),co in pd.terms()};assert len(rn)==len(rd)==1 and rn==rd,(expr,rn,rd);r=rn.pop()
 def image(pp):return sum(co*v**i*eta**((j-r)//3)for(i,j),co in pp.terms())
 return K.from_sympy(image(pn)/image(pd))
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):co=descend(co*yy**(weights[i]+weights[j]-6));C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert P==K.from_sympy(-(v-1)**4*(v+1)/(2*v**3))
for pair in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+pair)
CC=DM(C,(12,12),K);AA=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*AA.inv();assert(CC-graph*AA*graph.transpose()).is_zero_matrix
KC=s.QQ_I.frac_field(v,eta);a,b,c,d=Y;xi=(eta*(v*v+1)**2+4)/(4*v);frame0=s.Matrix.hstack(*[tensor_quad(e)for e in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,eta*b*b+b*c+xi*a*a+a*c]],*[s.I*e for e in WEDGES]);frame=DM.from_Matrix(frame0).convert_to(KC);R=frame*graph.convert_to(KC);W=frame*CC.convert_to(KC)*frame.transpose();wd=[co for row in W.to_list()for co in row];ii=KC.from_sympy(s.I);assert all(wd[RIGHT[j]]+ii*wd[j]==KC.zero for j in range(256));B=GaussianMultivariateFunctionField(v,eta);rr=[[B.from_fraction_field(KC,co)for co in row]for row in R.to_list()];delta=B.from_sympy(eta*v*(v*v-1)).real
for row in rr:
 for co in row:
  den=co.den
  while not den.is_constant():
   g=den.gcd(delta);assert not g.is_constant(),str(den);den=den//g
out={'status':'EXACT_CANONICAL_WEAK_SURFACE_RELATIONS_NO_GROWTH_YET','C':[[str(K.to_sympy(co))for co in row]for row in C],'R':[[str(KC.to_sympy(co))for co in row]for row in R.to_list()],'P':str(K.to_sympy(P)),'parameters':['v','eta'],'canonical_projection':['ab','ad','bd-a²','cd','d²-ac','eta*b²+bc+[eta*(v²+1)²+4]/(4v)*a²+ac'],'seconds':time.monotonic()-start};Path('work/2833_canonical_weak_surface_relations.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_CANONICAL_WEAK_SURFACE_ORIGINAL_PF_CYCLIC_DENOMINATORS_PASS',time.monotonic()-start,flush=True)
relations=[[(i,j,rr[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j][k]]for k in range(6)];H,steps=hilbert(relations,B,6);out={'status':'EXACT_GENERIC_CANONICAL_WEAK_SURFACE_H','H':H,'steps':steps,'seconds':time.monotonic()-start};Path('work/2833_canonical_weak_surface_growth.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_GENERIC_CANONICAL_WEAK_SURFACE_H',H,time.monotonic()-start,flush=True)
