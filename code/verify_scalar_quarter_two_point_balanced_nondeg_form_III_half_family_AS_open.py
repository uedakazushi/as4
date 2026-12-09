"""Every closed half-resonant H-open member is Koszul AS4.

Fresh original Pfaffians/cyclic tensor and exact finite apolar filtration.
No scratch, finite-field inference, generic-only rank, CAS, or PBW hypothesis.
"""
from pathlib import Path
import sys,json,time,hashlib,gzip
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_III_half_family_AS_open';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');data=json.loads(ip.read_text());dep=ROOT/data['uniform_kernel_dependency'];assert hashlib.sha256(dep.read_bytes()).hexdigest()==data['uniform_kernel_dependency_sha256']
rho=s.Symbol('rho',real=True);z=s.Symbol('z');local={'rho':rho,'z':z,'I':s.I};x,y,u,w=s.symbols('x y u w',real=True);chart=next(c for c in json.loads(dep.read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y,'u':u,'w':w}).subs({x:1,y:s.Rational(1,2),u:0,w:0})for c in row]for row in chart['polynomial_kernel']]);v=s.Matrix([s.sympify(c,locals=local)for c in data['v']]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
column=s.Matrix([C[i,j]for i,j in PAIRS]);native=native_pfaffians(column,(rho,),());gg=native['context'].gens();sub=list(gg);sub[0]=native['context'].constant(1);assert all(not p.compose(*sub)for ix,p in native['sources']);P=native['SS'].compose(*sub);assert P==4*gg[1]-1
X=s.Matrix([[s.sympify(c,locals=local)for c in row]for row in data['SS_to_wedge_graph']]);K=s.QQ.frac_field(rho);CC=DM.from_Matrix(C).convert_to(K);TG=DM.from_Matrix(s.eye(6).col_join(X)).convert_to(K);A=CC.extract(range(6),range(6));assert(CC-TG*A*TG.transpose()).is_zero_matrix
assert all(s.Poly(s.denom(s.cancel(co)),rho,domain=s.QQ).sqf_part().monic().as_expr()in[1,rho-s.Rational(1,4)]for co in X)
a,b,c,dd=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*q for q in WEDGES]);relations=frame*s.eye(6).col_join(X);WW=frame*C*frame.T;W=list(WW);assert all(s.cancel(W[RIGHT[j]]+s.I*W[j])==0 for j in range(256))
base=GaussianMultivariateFunctionField(rho);F=NativeQuadraticFunctionField(base,base.from_sympy(s.sympify(data['point_square'],locals=local)));fb=lambda e:F(base.from_sympy(s.cancel(e)));points=[]
for point in data['points']:
 pp=[]
 for co in point:
  expr=s.sympify(co,locals=local);pol=s.Poly(expr,z,domain=s.QQ_I);assert pol.degree()<=1;pp.append(fb(pol.nth(0))+fb(pol.nth(1))*F.generator)
 points.append(pp)
RR=[[fb(co)for co in row]for row in relations.tolist()];wd=[fb(co)for co in W];cycle=data['point_cycle']
for i,j in zip(cycle,cycle[1:]+cycle[:1]):assert all(not sum((points[i][a]*points[j][b]*RR[4*a+b][k]for a in range(4)for b in range(4)),F.zero)for k in range(6))
for i in [4,5]:assert all(not sum((points[i][a]*points[i][b]*RR[4*a+b][k]for a in range(4)for b in range(4)),F.zero)for k in range(6))
prime,im,at,root=data['embedding'];assert s.isprime(prime)and(im*im+1)%prime==0

def sample_base(co):
 def ev(p):return sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,c in p.to_dict().items())%prime
 den=ev(co.den);assert den;return(ev(co.real)+im*ev(co.imag))*pow(den,-1,prime)%prime
assert root*root%prime==sample_base(F.square)
def sample(co):return(sample_base(co.a)+root*sample_base(co.b))%prime
H=s.sympify(data['H'],locals=local);Hpoly=s.Poly(H,rho,domain=s.QQ_I)
def polynomial_unit(expr):
 p=s.Poly(expr,rho,domain=s.QQ_I);assert not p.is_zero
 while p.degree()>0:
  common=p.gcd(Hpoly);assert common.degree()>0,('unexpected_closed_pole',p.as_expr());p=p.exquo(common)
 return True
norm_records=[]
def norm_unit(nn):
 assert nn;n=s.sympify(str(nn.real),locals=local)+s.I*s.sympify(str(nn.imag),locals=local);d=s.sympify(str(nn.den),locals=local);polynomial_unit(n);polynomial_unit(d);norm_records.append({'numerator':str(s.factor(n,extension=s.I)),'denominator':str(s.factor(d))})
norm_unit(F.square)
for p in points:
 for co in p:polynomial_unit(s.sympify(str(co.a.den),locals=local));polynomial_unit(s.sympify(str(co.b.den),locals=local))
spaces={int(i):[points[j]for j in ids]for i,ids in data['spaces'].items()};table={int(i):tuple(v)for i,v in data['filtration'].items()};fil=certify(wd,F,sample,prime,spaces,points,table,int(data['full_space']),unit_callback=norm_unit);norms=fil.pop('pivot_norms');assert len(norms)==data['expected_norm_count']==202
# Actual AS counterexample: H(0) and P(0) are nonzero, and every old plane fails.
assert H.subs(rho,0)==-17
model_path=ROOT/data['old_model_dependency'];assert hashlib.sha256(model_path.read_bytes()).hexdigest()==data['old_model_dependency_sha256'];models=json.loads(gzip.decompress(model_path.read_bytes()));ell=s.Symbol('ell');e0=s.Matrix([s.sympify(c,locals={'ell':ell}).subs(ell,s.Rational(1,2))for c in models['first_candidate']]);e1=s.Matrix([s.sympify(c,locals={'ell':ell}).subs(ell,s.Rational(1,2))for c in models['second_candidate']]);psi=[]
for j in [1,2,3,4,5,7,8,9]:
 value=s.cancel(v[j]-e0[j]*v[10]-2*(e0[j]-e1[j])*v[11]);assert value!=0 and not value.has(rho);psi.append(str(value))
assert all(s.cancel(s.sympify(a)-s.sympify(b))==0 for a,b in zip(psi,data['rho_zero_Psi_values']))
report={'status':'PASS_ALL_CLOSED_H_OPEN_HALF_FAMILY_KOSZUL_AS4','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':data['scope'],'lambda':'1/2','v':data['v'],'P':data['P'],'H':data['H'],'original_Pfaffians_zero':495,'original_scalar_cyclic_components':256,'full_rank6_graph_schur_identity':True,'original_relation_basis_regular_on_P_unit':True,'point_fourcycle_edges':4,'fixed_nil_points':2,'filtration':fil,'pivot_norms_verified_H_units':len(norms),'unit_checks_including_discriminant':len(norm_records),'unit_norm_records':norm_records,'all_closed_argument':'Every initial denominator and all202 pivot determinant norms are units on H!=0; all exact coordinate/ideal/colon reconstructions therefore specialize on both roots of the finite etale quadratic point cover.','AS_argument':'Scalar-twisted-cyclic apolar annihilators form a two-sided ideal; flattening14641 gives Frobenius apolar algebra. Finite linear-ideal Koszul filtration makes that algebra Koszul, hence quadratic, so it equals the actual quadratic dual. Finite Frobenius Koszul dual in top degree4 implies original Koszul AS4 and H=(1-t)^-4.','rho0_counterexample':{'P':'-1','H':'-17','nonzero_eight_Psi_values':data['rho_zero_Psi_values']},'both_scalar_signs':'Gaussian conjugation; H has rational coefficients.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No assertion for the other H=0 values with P nonzero.','No half-projection candidate exhaustion or full third-form classification.','Isomorphism/automorphism classification not yet integrated.','Independent audit, novelty research and global AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,ensure_ascii=False,default=int)+'\n');print('PASS_ALL_CLOSED_HALF_FAMILY_H_OPEN_KOSZUL_AS4',len(norms),time.monotonic()-st,flush=True)
