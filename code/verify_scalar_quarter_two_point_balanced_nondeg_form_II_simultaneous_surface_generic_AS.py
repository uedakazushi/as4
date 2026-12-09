"""Original two-parameter surface: exact polynomial identities and generic-AS premises.

Interpolation is not used by this replay. The generic all-degree AS proof is
written separately; all closed AS regularity and ambient coverage are unproved.
"""
import hashlib,itertools,json,sys,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from apolar_native_quadratic_filtration import Matrix
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_axis_family_input','proved_uniform_AS_input','proved_curve_input']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
x,r=s.symbols('x r',real=True);local={'x':x,'r':r};nums=[s.sympify(c,locals=local)for c in literal['numerators']];den=[s.sympify(c,locals=local)for c in literal['denominators']];values=[s.cancel(a/b)for a,b in zip(nums,den)];assert len(values)==12 and values[11]==1
expected_den=[32*(x+r)**4*(x-r)**5,8*(x*x-r*r)**2,16*(x*x-r*r)**2,4*(x+r)**2*(x-r)**3,16*(x*x-r*r)**2,8*(x+r)**2*(x-r),16*(x+r)*(x-r)**2,32*(x*x-r*r),8*(x*x-r*r)**2,s.Integer(16),4*(x*x-r*r),s.Integer(1)];assert all(s.expand(a-b)==0 for a,b in zip(den,expected_den))
y=(x*x-r*r)/4;xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:x,yy:y,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);D=den[0];scaled=[s.Poly(s.cancel(D*a/b),x,r,domain=s.QQ).as_expr()for a,b in zip(nums,den)];ctx=fmpq_mpoly_ctx.get(('x','r'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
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
print('PASS_ALL_ORIGINAL_SURFACE_PF15_CYCLIC256_P_AND_REGULAR_COFACTOR_RELATIONS',flush=True)
old=json.loads((ROOT/literal['proved_axis_family_input']).read_text());assert all(s.cancel(value.subs(x,0)-s.sympify(co,locals={'r':r}))==0 for value,co in zip(values,old['u']))
curve=json.loads((ROOT/literal['proved_curve_input']).read_text());assert all(s.cancel(value.subs(r,-1)-s.sympify(co,locals={'x':x}))==0 for value,co in zip(values,curve['u']))
assert s.cancel(y*(values[10]-y)-r)==0
characters=[0,2,1,0,2,1,1,0,2,0,2,1];weights=[2,1,0,0,2,1,2,2,1,1,0,0]
for j,(num,di)in enumerate(zip(nums,den)):
 degrees={sum(mon)for mon,co in s.Poly(di,x,r,domain=s.QQ).terms()};assert len(degrees)==1;degree=next(iter(degrees));assert all((2*(sum(mon)-degree)-(characters[j]-1))%3==0 for mon,co in s.Poly(num,x,r,domain=s.QQ).terms())
for row,(i,j)in enumerate(PAIRS):
 for k in range(12):
  if N[row,k]:assert all((characters[k]+2*sum(mon)-weights[i]-weights[j])%3==0 for mon,co in s.Poly(N[row,k],x,r,domain=s.QQ).terms())
f1expr=(x+3*r)*(x*x-r*r)-8;f2expr=(x+r)*(x-r)**2-8;assert (r*(x*x-r*r)*f1expr*f2expr).subs({x:0,r:-1})!=0
report={
 'status':'PASS_ORIGINAL_SIMULTANEOUS_SURFACE_GENERIC_AS_FINITE_PREMISES',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'projection_y':'(x²-r²)/4','original_P':'r²*((x+3r)*(x²-r²)-8)*((x+r)*(x-r)²-8)^4/[32*(x+r)^5*(x-r)^6]',
 'all_closed_candidate_open':'r*(x²-r²)*((x+3r)*(x²-r²)-8)*((x+r)*(x-r)²-8)!=0',
 'original_border_Pfaffians_verified':15,'original_cyclic_coefficients_verified':256,
 'regular_relation_basis':'Polynomial Pfaffian cofactor satisfies A*cofactor=Pscaled*I; original borderPf/Punit gives rank6 Schur factorization. Frame graph has symmetric part the prescribed six independent quadrics. All denominators divide declared D and Pscaled, hence regular on the whole candidate open.',
 'whole_x_zero_axis_alignment':'All12 original coordinates exactly the proved B_r; in particular (0,-1) is a known Koszul AS4 point with finite actual dual146410.',
 'geometric_generic_AS_reason':'Written finite-flat actual dual open through (0,-1) and each internal-degree bar-complex rank comparison prove Koszul over QQ(i)(x,r), then finite Frobenius dual gives AS4/H=(1-t)^(-4).',
 'conditional_AS_member_isomorphisms':'Exists zeta³=1 with (xprime,rprime)=(zeta²*x,zeta²*r), equivalently xprime/rprime=x/r and rprime³=r³; Aut_gr=Gm.',
 'intrinsic_parameter_recovery':'r=y*(u10-y) on normalized u11=1',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['All-closed AS regularity off the already proved x0 axis is not claimed.','No full simultaneous-parameter candidate coverage or irreducible-component assertion.','Global classification and independent audits remain open.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_ORIGINAL_SIMULTANEOUS_SURFACE_GENERIC_AS_FINITE_PREMISES',time.monotonic()-start,flush=True)
