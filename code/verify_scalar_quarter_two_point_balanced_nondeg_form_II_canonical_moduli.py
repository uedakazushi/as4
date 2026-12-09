import sys,json,time,itertools,hashlib
from functools import lru_cache
from pathlib import Path
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_canonical_moduli'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['family_input','proved_AS_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
proved=json.loads((ROOT/literal['proved_AS_dependency']).read_text());assert proved['status']=='PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4'
x,r=s.symbols('x r',real=True);local={'x':x,'r':r};nums=[s.sympify(c,locals=local)for c in family['numerators']];den=[s.sympify(c,locals=local)for c in family['denominators']];values=[s.cancel(a/b)for a,b in zip(nums,den)];assert len(values)==12 and values[11]==1
expected_den=[32*(x+r)**4*(x-r)**5,8*(x*x-r*r)**2,16*(x*x-r*r)**2,4*(x+r)**2*(x-r)**3,16*(x*x-r*r)**2,8*(x+r)**2*(x-r),16*(x+r)*(x-r)**2,32*(x*x-r*r),8*(x*x-r*r)**2,s.Integer(16),4*(x*x-r*r),s.Integer(1)];assert all(s.expand(a-b)==0 for a,b in zip(den,expected_den))
y=(x*x-r*r)/4;xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:x,yy:y,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);D=den[0];scaled=[s.Poly(s.cancel(D*a/b),x,r,domain=s.QQ).as_expr()for a,b in zip(nums,den)];ctx=fmpq_mpoly_ctx.get(('x','r'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for c,(i,j)in zip(N*s.Matrix(scaled),PAIRS):p=s.Poly(s.expand(c),x,r,domain=s.QQ);C[i][j]=ctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()});C[j][i]=-C[i][j]
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
Pscaled=pf(tuple(range(6)));assert Pscaled
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
xg,rg=ctx.gens();DP=32*(xg+rg)**4*(xg-rg)**5;f1=(xg+3*rg)*(xg*xg-rg*rg)-8;f2=(xg+rg)*(xg-rg)**2-8;expected_num=rg*rg*f1*f2**4;expected_den_poly=32*(xg+rg)**5*(xg-rg)**6;assert Pscaled*expected_den_poly==DP**3*expected_num
# Polynomial Pfaffian cofactor formula gives a global regular inverse on Punit.
cofactor=[[ctx.constant(0)for j in range(6)]for i in range(6)]
for i,j in itertools.combinations(range(6),2):cofactor[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]));cofactor[j][i]=-cofactor[i][j]
assert all(sum((C[i][k]*cofactor[k][j]for k in range(6)),ctx.constant(0))==(Pscaled if i==j else ctx.constant(0))for i in range(6)for j in range(6))
# C/D is rank6 on the declared open by the original border Pfaffians and Punit;
# R=frame*(C[:,S]*cofactor/Pscaled) is a regular normalized six-relation basis.
B=GaussianMultivariateFunctionField(x,r)
def pb(p):return GaussianMultivariateFraction(B,p,B.polynomial_zero,B.polynomial_one,False)
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+x*a*a+y*a*c]],*[s.I*q for q in WEDGES]);frame=Matrix([[B.from_sympy(co)for co in row]for row in frame0.tolist()],12,B);CB=Matrix([[pb(co)for co in row]for row in C],12,B);Wmat=frame*CB*frame.transpose();W=[co for row in Wmat.data for co in row];ii=B.from_sympy(s.I);assert all(not(W[RIGHT[j]]+ii*W[j])for j in range(256))

graph=[[B.one if i==j else B.zero for j in range(6)]for i in range(6)]
for i in range(6,12):graph.append([pb(sum((C[i][k]*cofactor[k][j]for k in range(6)),ctx.constant(0)))/pb(Pscaled)for j in range(6)])
RR0=(frame*Matrix(graph,6,B)).data;W0=[co/pb(DP)for co in W]
a,beta=s.symbols('alpha beta',real=True);BA=GaussianMultivariateFunctionField(a,r);BM=GaussianMultivariateFunctionField(a,beta);weights=[0,1,1,2];cols=[1,2,3,3,4,2]
def shift(p):return BA.context.from_dict({(int(m[0]),int(m[0]+m[1])):co for m,co in p.to_dict().items()})
def image(co,power):
 v=GaussianMultivariateFraction(BA,shift(co.real),shift(co.imag),shift(co.den));v*=BA.from_sympy(r**power)
 for poly in [v.real,v.imag,v.den]:assert all(m[1]%3==0 for m in poly.to_dict()),('NOT_MODULI_INVARIANT',power,str(v))
 def divide3(poly):return BM.context.from_dict({(int(m[0]),int(m[1]//3)):co for m,co in poly.to_dict().items()})
 return GaussianMultivariateFraction(BM,divide3(v.real),divide3(v.imag),divide3(v.den))
Rcan=[[image(RR0[4*i+j][k],cols[k]-weights[i]-weights[j])for k in range(6)]for i,j in itertools.product(range(4),repeat=2)];assert len(Rcan)==16 and all(len(row)==6 for row in Rcan)
Wcan=[]
for j,co in enumerate(W0):
 word=[];jj=j
 for _ in range(4):word.append(jj%4);jj//=4
 Wcan.append(image(co,2-sum(weights[t]for t in word)))
assert len(Wcan)==256
for row,written in zip(Rcan,literal['R']):
 for co,word in zip(row,written):assert co==BM.from_sympy(s.sympify(word,locals={'alpha':a,'beta':beta,'I':s.I}))
for co,word in zip(Wcan,literal['W']):assert co==BM.from_sympy(s.sympify(word,locals={'alpha':a,'beta':beta,'I':s.I}))
# Projection and quotient parameters are checked independently of the coefficient table.
qa,qb,qc,qd=Y;qcan=[qa*qb,qa*qd,qb*qd-beta*qa*qa,qc*qd,qd*qd-beta*qa*qc,qb*qb+qb*qc+a*beta*qa*qa+beta*(a*a-1)*qa*qc/4]
for k,q in enumerate(qcan):
 expected=tensor_quad(q)
 for i,j in itertools.product(range(4),repeat=2):assert Rcan[4*i+j][k]+Rcan[4*j+i][k]==2*BM.from_sympy(expected[4*i+j])
H1=beta*(a+3)*(a*a-1)-8;H2=beta*(a+1)*(a-1)**2-8;delta=beta*(a*a-1)*H1*H2
assert s.expand(delta.subs({a:x/r,beta:r**3})-r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8))==0
# Wdesc is a nonzero scalar multiple r² of the full generator transform of W.
native_delta=BM.from_sympy(delta).real;audited_denominators=set()
for co in [co for row in Rcan for co in row]+Wcan:
 denominator=co.den;key=str(denominator)
 if key in audited_denominators:continue
 while denominator.total_degree()>0:
  gg=denominator.gcd(native_delta);assert gg.total_degree()>0,('CANONICAL_POLE',key);denominator=denominator//gg
 audited_denominators.add(key)
assert any(Wcan);ii=BM.from_sympy(s.I);assert all(not(Wcan[RIGHT[j]]+ii*Wcan[j])for j in range(256))
report={'status':'PASS_EXACT_CANONICAL_TWO_INVARIANT_MODULI_PRESENTATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'relations_descended':96,'highest_coefficients_descended':256,'original_Pfaffians':15,'original_cyclic_coefficients':256,'generator_rescaling':'diag(1,r^-1,r^-1,r^-2)','relation_column_rescaling':'diag(r,r²,r³,r³,r4,r²)','highest_scalar_power':2,'audited_canonical_denominators':len(audited_denominators),'candidate_open':str(delta),'full_isomorphisms':'Canonical(alpha,beta)~Canonical(alpha_prime,beta_prime) iff alpha_prime=alpha and beta_prime=beta','Aut_gr':'Gm','AS_reason':'Every allowed closed pair becomes the proved original surface after adjoining r with r³=beta. Both generator and relation-column changes are invertible; Koszul AS4 and the Hilbert series descend faithfully. No cube root occurs in the final defining coefficients.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Explicit family only; full original candidate coverage, global classification and independent audit remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_EXACT_CANONICAL_MODULI_PRESENTATION',time.monotonic()-start,flush=True)
