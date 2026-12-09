import sys,json,time,itertools
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import quotient,hilbert
start=time.monotonic();z=s.Symbol('z');f=5*z**4-2*z**3-2*z*z-2*z+2;pol=s.Poly(s.expand(f.subs(z,z-s.I)*f.subs(z,z+s.I)),z,domain=s.QQ);assert pol.is_irreducible;assert s.Poly(f,z,domain=s.QQ_I).is_irreducible;F=s.QQ.algebraic_field((pol,z));aa=F.unit;ff=s.Poly(s.expand(f.subs(z,z-s.I)),z,domain=s.QQ_I);A=sum(s.expand(c).as_real_imag()[0]*z**j for(j,),c in ff.terms());B=sum(s.expand(c).as_real_imag()[1]*z**j for(j,),c in ff.terms())
def ev(poly):
 pp=s.Poly(poly,z,domain=s.QQ);return sum((F.from_sympy(c)*aa**j for(j,),c in pp.terms()),F.zero)
ii=-ev(A)/ev(B);q=aa-ii;assert ii*ii==-F.one and 5*q**4-2*q**3-2*q*q-2*q+2==F.zero;p=-(q-1)*(q-2)/(2*q-1);assert p*p+q*q+2*q-2==F.zero and 2*p*q+q*q-p-3*q+2==F.zero
x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());ch=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(t):t for t in params}).subs({x:1,y:1,u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);values=[1-p,p+2*q-2,p+q-1,1-p-q,p/2,F.one,p+q,p+2*q,p,q,F.one,F.zero];C=[[F.zero for j in range(12)]for i in range(12)]
for row,(i,j)in zip(N.tolist(),PAIRS):co=sum((F.from_sympy(c)*v for c,v in zip(row,values)),F.zero);C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
CC=DM(C,(12,12),F);AA=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*AA.inv();assert(CC-graph*AA*graph.transpose()).is_zero_matrix
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(v)for v in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+a*a+a*c]],*[s.I*v for v in WEDGES])
def gauss(co):re,im=s.expand(co).as_real_imag();return F.from_sympy(re)+ii*F.from_sympy(im)
frame=DM([[gauss(co)for co in row]for row in frame0.tolist()],(16,12),F);RR=(frame*graph).to_list();WW=frame*CC*frame.transpose();wd=[co for row in WW.to_list()for co in row];assert all(wd[RIGHT[j]]+ii*wd[j]==F.zero for j in range(256));print('EXACT_QUARTIC_FIELD_ORIGINAL_CANDIDATE_PASS',time.monotonic()-start,flush=True)
relations=[[(i,j,RR[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if RR[4*i+j][k]]for k in range(6)];H,steps=hilbert(relations,F,6);print('EXACT_ZERO_CHART_PRIMAL_H',H,time.monotonic()-start,flush=True)
def ser(co):return list(map(str,co.to_list()))
Path('work/2803_zero_chart_exact_growth.json').write_text(json.dumps({'status':'EXACT_CANDIDATE_ZERO_CHART_QUARTIC_FIELD_PRIMAL_GROWTH','quartic_q':str(f),'primitive_degree8':str(pol.as_expr()),'i_as_primitive':ser(ii),'q_as_primitive':ser(q),'p_as_primitive':ser(p),'P_as_primitive':ser(P),'compact_u':list(map(ser,values)),'relations':[[ser(co)for co in row]for row in RR],'H':H,'steps':steps,'scope':'One irreducible QQ(i) quartic family of four conjugate closed candidates; full zero-chart coverage additionally needs verified original necessities.','seconds':time.monotonic()-start},separators=(',',':'))+'\n');print('EXACT_ZERO_CHART_GROWTH_PASS',time.monotonic()-start,flush=True)
