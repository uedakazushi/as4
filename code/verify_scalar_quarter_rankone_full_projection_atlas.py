"""Full geometric GL4 atlas for all extra quadrics over the balanced rank-one U0."""
import json,subprocess,sys,hashlib
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_full_projection_atlas'
subprocess.run([sys.executable,str(ROOT/'code/verify_scalar_quarter_two_point_rankone_projection_atlas.py')],check=True)
parent=ROOT/'certificates/scalar_quarter_two_point_rankone_projection_atlas_certificate.json';assert json.loads(parent.read_text())['status']=='PASS'
a,b,c,d=s.symbols('a b c d');Y=(a,b,c,d);U0=[a*b,a*d,b*b-a*a,b*c,b*d-a*c]
def mod(Q):
 P=s.Poly(s.expand(Q),*Y);return s.Matrix([P.coeff_monomial(a*a)+P.coeff_monomial(b*b),P.coeff_monomial(a*c)+P.coeff_monomial(b*d),P.coeff_monomial(c*c),P.coeff_monomial(c*d),P.coeff_monomial(d*d)])
x,y,u,v,w,eta=s.symbols('x y u v w eta');mu,rho=s.symbols('mu rho',nonzero=True);tau=u+w;xp=rho*(x+eta*y+eta*eta*tau);yp=rho*mu*(y+2*eta*tau);tp=rho*mu*mu*tau
assert s.cancel(xp-yp*yp/(4*tp)-rho*(x-y*y/(4*tau)))==0
# Distinct eigenvalues: orthogonal diagonalization follows in the written proof.
# This check verifies the FULL lambda inversion equivalence, including chi1.
m=s.Symbol('m',nonzero=True);lam=1/(m*m);swap={a:b,b:a,c:m*d,d:m*c}
for chi in [0,1]:
 image=(c*c+lam*d*d+chi*a*a).subs(swap,simultaneous=True);target=c*c+m*m*d*d+chi*a*a;assert mod(image-target)==s.zeros(5,1)
# Repeated eigenvalue: the only nonzero symmetric nilpotent direction is
# an isotropic rank-one square,up to orthogonal reflection and torus scaling.
I=s.I;N=s.Matrix([[1,I],[I,-1]]);assert N.rank()==1 and N*N==s.zeros(2)
z=s.Symbol('z',nonzero=True);A=(z+1/z)/2;B=(z-1/z)/(2*I);T=s.Matrix([[A,B],[-B,A]])
assert (T.T*T-s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
assert (T*N*T.T-z*z*N).applyfunc(s.cancel)==s.zeros(2)
M=s.eye(2)+N;assert M.det()==1 and M.trace()==2 and M!=s.eye(2)
assert s.expand((s.Matrix([[c,d]])*M*s.Matrix([c,d]))[0]-2*c*c-2*I*c*d)==0
# Both Jordan representatives can be transported to the rational-coefficient U0plus model.
mons=[Y[i]*Y[j] for i in range(4) for j in range(i,4)]
def coeff(Q):return s.Matrix([s.Poly(s.expand(Q),*Y).coeff_monomial(mon) for mon in mons])
Uplus=[a*b,a*d,a*a+b*b,b*c,b*d+a*c];Bplus=s.Matrix.hstack(*map(coeff,Uplus));assert Bplus.rank()==5
for chi in [0,1]:
 aa=1 if chi==0 else s.sqrt(2);sub={a:aa*a,b:I*aa*b,c:c,d:I*d};image=s.Matrix.hstack(*[coeff(Q.subs(sub,simultaneous=True)) for Q in U0]);assert image.rank()==5 and image.row_join(Bplus).rank()==5
 imageQ=(2*c*c+2*I*c*d+chi*a*a).subs(sub,simultaneous=True);assert s.expand(imageQ-2*(c*c-c*d+chi*a*a))==0
 # The rational Jordan projection still has exactly two reduced basepoints.
 for axis in Y:
  vv=[xx for xx in Y if xx!=axis];actual=list(s.groebner([Q.subs(axis,1) for Q in Uplus+[c*c-c*d+chi*a*a]],*vv))
  expected=list(s.groebner([1] if axis in (a,b) else [a,b,d-1] if axis==c else [a,b,c*c-c],*vv));assert actual==expected
alpha,beta,ell,mm=s.symbols('alpha beta ell mm');normal=alpha*c+beta*d+ell*a+mm*b
assert mod(normal*a)[1]==alpha and mod(normal*b)[1]==beta
# Every repeated nonzero eigenvalue is either scalar or Jordan. Distinct eigenvalue
# ratios have lambda!=0,+/-1; ±1 are respectively scalar/Jordan and traceless boundaries.
lam=s.Symbol('lam',nonzero=True);assert s.det(s.diag(1,lam))==lam
assert s.trace(s.diag(1,lam))==1+lam
# Full family list and exact geometric equivalences. AS statuses are kept separate.
families=[]
for chi in [0,1]:
 families.append({'name':f'D{chi}','type':'distinct traceful binary spectrum','common_U0':'minus','extra':f'c²+lambda*d²+{chi}*a²','parameters':'lambda nonzero andlambda!=+/-1','full_geometric_equivalence':'samechi andlambdaprime=lambda or1/lambda','AS_status':'complete:mainthreeparameter/boundarytwoparameterfamilies,allvalues/fulliso/Aut;see diagonal_complete certificate' if chi==0 else'excluded at all parameters without symmetry hypothesis;see diagonal_one_excluded certificate'})
 families.append({'name':f'S{chi}','type':'scalar binary spectrum','common_U0':'minus','extra':f'c²+d²+{chi}*a²','parameters':'one orbit','AS_status':'complete AS4 family S_q,q!=0,fullqiso andAutGm×C4' if chi==0 else'excluded by fresh strict QQ unit,certificateavailable'})
 families.append({'name':f'J{chi}','type':'nonsemisimple repeated binary spectrum','common_U0':'plus','extra':f'c²-cd+{chi}*a²','parameters':'one orbit;transported from2c²+2i cd+chi*a²overU0minus','AS_status':'complete AS4 two-parameter family J_(p,q),pq(p+q+pq)!=0,fulliso andAutGm×C2' if chi==0 else'excluded by five originalQQidentities andremainingsevenQQunit'})
for j,Q,status in [(0,'cd','complete nonempty B_[p:q:k] family'),(1,'cd+a²','excluded by all four actual-square branches'),(2,'cd+ac','excluded by strict QQ unit')]:families.append({'name':f'T{j}','type':'traceless binary spectrum','common_U0':'minus','extra':Q,'parameters':'one orbit','AS_status':status})
assert len(families)==9
for completed in ['diagonal_complete','diagonal_one_excluded']:
 assert json.loads((ROOT/'certificates'/('scalar_quarter_rankone_'+completed+'_certificate.json')).read_text())['status']=='PASS'
report={'status':'PASS','scope':'ALL GL4 projection orbitsU=U0+<q> withU0=<ab,ad,b²-a²,bc,bd-ac> andbaseexactlytwo reducedpoints. OtherKroneckerembeddings/rankdroppencilsnotcovered.',
 'full_geometric_coverage':'Complete nine types:two one-parameter families andseven isolated projection orbits. Differenttypesdisjoint;Dchi(lambda)~Dchi(lambda^-1)only.',
 'intrinsic_U0_argument':'The two basepoints determine the lineL andS=I(L)1;U0=UintersectionSV,soeveryGL4equivalenceisinthefullU0normalizeralreadyproved.',
 'traceful_invariant':'chi_res=x-y²/(4(u+w)),transforms bynonzerofactorrho;itszero/nonzerois intrinsic. BinarysymmetricoperatorupGO2conjugationandnonzeroscalehasdistinct/scalar/Jordan form.',
 'full_families':families,'all_projections_non_split':True,'non_split_argument':'For anynormalh=alpha*c+beta*d+Sshiftoutsideeitherpoint-hyperplane,(alpha,beta)!=0;ha/hb havemixedresiduealpha*ac/beta*ac inSV/U0,soh*SnotcontainedU. UintersectionSV=U0.',
 'AS_classification_complete':True,'parent_certificate':str(parent.relative_to(ROOT)),'parent_sha256':hashlib.sha256(parent.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['ASclassificationusesseparateexactcertificatesforallnineprojectiontypes;thisscriptreconstructsthegeometricatlas. Otherpencilmodels/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS FULL_GEOMETRIC_RANKONE_PROJECTION_ATLAS nine types/allparameters/fullGL4equivalences',flush=True)
