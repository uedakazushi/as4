from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
from flint import fmpq_poly
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_degree2_Koszul import decode
from first_I_resonant_third_degree40_open import leafpoly,qqpoly
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));d=json.load(open('work/5084_third_raw_principal_P_boundary_structure.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(lit['f_square'],E));P=decode(d['raw_P'],F);assert not P.b;P0,P1=P.a.a,P.a.b;u=fmpq_poly([0,1]);records={}
def inverse(p,g):
 gg,s,t=p.xgcd(g);assert gg.degree()==0 and gg[0];return(s/gg[0])%g
def leaf(v,g):
 assert not v.imag;return(leafpoly(v.real)*inverse(leafpoly(v.den),g))%g
def kval(v,r,g):return(leaf(v.a,g)+r*leaf(v.b,g))%g
cases=[('u²-6u+1','u^2-6*u+1',(3-u)/2),('u²+6u+1','u^2+6*u+1',(3+u)/2),('u²-34u+1','u^2-34*u+1',(17-u)/12),('u²+34u+1','u^2+34*u+1',(17+u)/12)]
for name,formula,rzero in cases:
 g=qqpoly(formula);rzero%=g;assert not(rzero*rzero-2)%g;rz=-rzero;A0,B0=kval(P0,rzero,g),kval(P1,rzero,g);A1,B1=kval(P0,rz,g),kval(P1,rz,g);sq=kval(E.square,rz,g);n=(A1*A1-sq*B1*B1)%g;print('QUADRATIC_GRAPHS',name,'Pzero_coeffs',not A0,not B0,'Punit_normgcd',n.gcd(g).degree(),flush=True);assert n.gcd(g).degree()==0
 rec={'Pzero_r_graph':str(rzero),'Punit_r_graph':str(rz),'Punit_Y_norm_remainder':str(n)}
 if not A0 and not B0:rec['critical_r_all_Y_Pzero']=True
 else:
  assert A0.gcd(g).degree()==0 and B0.gcd(g).degree()==0
  yy=(A0*inverse(B0,g))%g;assert not(yy*yy-kval(E.square,rzero,g))%g
  rec.update(critical_r_all_Y_Pzero=False,critical_Punit_Y_graph_plus=str(yy),critical_Pzero_Y_graph_minus=str(-yy))
 records[formula]=rec
g=qqpoly('u^4-120*u^3+270*u^2-120*u+1')
def pair(v):return(leaf(v.a,g),leaf(v.b,g))
def plus(a,b):return((a[0]+b[0])%g,(a[1]+b[1])%g)
def neg(a):return(-a[0],-a[1])
def mul(a,b):return((a[0]*b[0]+2*a[1]*b[1])%g,(a[0]*b[1]+a[1]*b[0])%g)
def inv(a):
 n=(a[0]*a[0]-2*a[1]*a[1])%g;ni=inverse(n,g);return((a[0]*ni)%g,(-a[1]*ni)%g)
A,Bb,sq=pair(P0),pair(P1),pair(E.square)
ny=plus(mul(A,A),neg(mul(sq,mul(Bb,Bb))))
rzero=(-ny[0]*inverse(ny[1],g))%g;assert not(rzero*rzero-2)%g
A0,B0=kval(P0,rzero,g),kval(P1,rzero,g);assert A0.gcd(g).degree()==0 and B0.gcd(g).degree()==0
yy=(A0*inverse(B0,g))%g;assert not(yy*yy-kval(E.square,rzero,g))%g
rz=-rzero;A1,B1=kval(P0,rz,g),kval(P1,rz,g);nn=(A1*A1-kval(E.square,rz,g)*B1*B1)%g;assert nn.gcd(g).degree()==0
records['quartic']={'critical_r_graph':str(rzero),'Punit_r_graph':str(rz),'critical_Punit_Y_graph_plus':str(yy),'critical_Pzero_Y_graph_minus':str(-yy),'complement_Punit_Y_norm_remainder':str(nn)}
print('QUARTIC_EXACT_CRITICAL_r_Y_PLUS_UNIT_MINUS_ZERO_COMPLEMENT_ALL_UNIT',time.monotonic()-st,flush=True)
out={'status':'PASS_EXACT_ALL_REMAINING_NONZERO_U_PUNIT_AND_PZERO_GRAPH_SEPARATION','records':records,'seconds':time.monotonic()-st};Path('work/5085_third_Punit_boundary_graphs.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
