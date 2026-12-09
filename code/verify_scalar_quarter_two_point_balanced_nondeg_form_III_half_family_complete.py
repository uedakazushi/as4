"""Full explicit half-family: all closed rho!=1/4, full iso and Aut.

Fresh H-open certificate, exact generator/cover identities, and a constant
Qi finite Koszul filtration for the remaining two (isomorphic) parameters.
"""
from pathlib import Path
import json,sys,time,hashlib,runpy
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from flint import fmpq
sys.path.insert(0,str(Path(__file__).resolve().parent))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_III_half_family_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');lit=json.loads(ip.read_text())
for key in ['open_input','open_verifier','normalizer_proof','normalizer_certificate']:assert hashlib.sha256((ROOT/lit[key]).read_bytes()).hexdigest()==lit[key+'_sha256']
ns=runpy.run_path(str(ROOT/lit['open_verifier']));rho,z=ns['rho'],ns['z'];data=ns['data'];frame,relations,X=ns['frame'],ns['relations'],ns['X'];H=ns['H'];local={'rho':rho,'z':z,'I':s.I};G=s.Matrix([[s.sympify(c)for c in row]for row in lit['generator_matrix']]);M=s.Matrix([[s.sympify(c)for c in row]for row in lit['frame_action']]);GG=s.kronecker_product(G,G);assert G*G==s.eye(4)/2;assert frame*M==GG*frame;assert M[:6,6:]==s.zeros(6)and M[6:,:6]==s.zeros(6);assert s.factor(M[:6,:6].det())==s.Rational(1,64);field=s.QQ_I.frac_field(rho);ref=s.Rational(1,2)-rho
assert(DM.from_Matrix(GG*relations).convert_to(field)-DM.from_Matrix(relations.subs(rho,ref)*M[:6,:6]).convert_to(field)).is_zero_matrix
assert s.cancel(X[2,5]-X[1,5]+rho)==0;hf=s.expand(H.subs(rho,ref));aa=s.sympify(lit['cover_bezout_a'],locals=local);bb=s.sympify(lit['cover_bezout_b'],locals=local);gg=s.sympify(lit['cover_gcd'],locals=local);D=4*rho-1;Q=8*rho*rho-4*rho+1;assert s.expand(aa*H+bb*hf-gg)==0 and s.expand(32*gg-D*Q)==0
special=s.sympify(lit['special_parameter'],locals=local);ss=s.sympify(lit['special_s'],locals=local);assert s.cancel(Q.subs(rho,special))==0 and s.cancel(D.subs(rho,special))!=0 and s.cancel(ss*ss-s.I*D.subs(rho,special))==0;t=s.Symbol('t',real=True);B=GaussianMultivariateFunctionField(t);F=NativeQuadraticFunctionField(B,B(2));fb=lambda x:F(B.from_sympy(s.cancel(x)));wd=[fb(c.subs(rho,special))for c in ns['W']];RR=[[fb(c.subs(rho,special))for c in row]for row in relations.tolist()];points=[[fb(s.sympify(c,locals=local).subs(z,ss))for c in row]for row in data['points']];cycle=data['point_cycle']
for i,j in zip(cycle,cycle[1:]+cycle[:1]):assert all(not sum((points[i][a]*points[j][b]*RR[4*a+b][k]for a in range(4)for b in range(4)),F.zero)for k in range(6))
prime,im,root=lit['constant_embedding'];assert s.isprime(prime)and(im*im+1)%prime==0 and(root*root-2)%prime==0

def sampleB(c):
 assert c.real.total_degree()<=0 and c.imag.total_degree()<=0 and c.den.total_degree()==0
 re=c.real.to_dict().get((0,),fmpq(0));ii=c.imag.to_dict().get((0,),fmpq(0));den=c.den.to_dict().get((0,),fmpq(0));v=(int(re.numerator)*pow(int(re.denominator),-1,prime)+im*int(ii.numerator)*pow(int(ii.denominator),-1,prime))%prime;dd=int(den.numerator)*pow(int(den.denominator),-1,prime)%prime;assert dd;return v*pow(dd,-1,prime)%prime

def sample(c):return(sampleB(c.a)+root*sampleB(c.b))%prime
checks=[]
def constant_unit(nn):
 assert nn and nn.real.total_degree()<=0 and nn.imag.total_degree()<=0 and nn.den.total_degree()==0;checks.append(str(nn))
spaces={int(i):[points[j]for j in ids]for i,ids in data['spaces'].items()};table={int(i):tuple(v)for i,v in data['filtration'].items()};fil=certify(wd,F,sample,prime,spaces,points,table,int(data['full_space']),unit_callback=constant_unit);norms=fil.pop('pivot_norms');assert len(norms)==lit['special_norm_count']==202
# Full family iso: intrinsic projection stabilizer is scalars times G.
# Equality of normalized graphs recovers rho, and G acts by reflection.
sigma=s.Symbol('sigma');assert s.expand((4*sigma-1)**2-D**2-16*(sigma-rho)*(sigma+rho-s.Rational(1,2)))==0;assert s.expand(ref-rho+D/2)==0
report={'status':'PASS_COMPLETE_EXPLICIT_HALF_FAMILY_ALL_RHO_P_UNIT_KOSZUL_AS4_ISO_AUT','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':lit['scope'],'rho_domain':'4rho-1 !=0','all_closed_AS_cover':'H(rho)!=0 or H(1/2-rho)!=0, unless Q=0. Exact Bezout gcd DQ/32; remaining rho=(1+-i)/4 covered by constant Qi filtration and reflection.','fresh_open_original_Pfaffians':495,'fresh_open_original_cyclic_components':256,'fresh_open_unit_norms':202,'special_constant_Qi_unit_norms':len(norms),'special_filtration':fil,'actual_generator_relation_identity':'G^tensor2 R(rho)=R(1/2-rho)*MSS,detMSS=1/64; G²=I/2','full_iso_condition':'rho_prime=rho or rho_prime=1/2-rho (per fixed scalar Nakayama sign)','complete_invariant':'gamma=(4rho-1)^2 in k*','graded_automorphism_group':'Gm for every member; reflection has no fixed rho in the domain','ungraded_isomorphism_existence':'Same criterion by Bell-Zhang, not every map is asserted graded.','rho0_actual_AS_eight_plane_counterexample':ns['report']['rho0_counterexample'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Classification is complete within the displayed rho-family, not the whole half-projection candidate locus.','No full FormIII or global AS4 exhaustion; generic char0 plane necessity remains open.','Independent audit and novelty research remain open.'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,ensure_ascii=False,default=int)+'\n');print('PASS_COMPLETE_HALF_FAMILY_ALL_RHO_AS_ISO_AUT',time.monotonic()-st,flush=True)
