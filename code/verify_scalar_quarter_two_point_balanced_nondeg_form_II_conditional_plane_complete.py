"""Complete the explicit candidate plane, including its normalization boundary.

The eight plane conditions are assumptions, not proved original necessities.
"""
from pathlib import Path
import sympy as s,json,time,sys,itertools,hashlib,os,shutil,subprocess,tempfile
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
from flint import fmpq,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_conditional_plane_complete'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_weak_surface','proved_Ay_family']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
weak_dependency=json.loads((ROOT/literal['proved_weak_surface']).read_text());assert weak_dependency['status']=='PASS_ALL_CLOSED_RATIONAL_WEAK_SURFACE_GROWTH_EXCLUSION'and weak_dependency['H']==[1,4,10,20,35,56,88]
assert json.loads((ROOT/literal['proved_Ay_family']).read_text())['status']=='PASS_ALL_CLOSED_FORM_II_Y_AS_FAMILY'
x,y,u,w=s.symbols('x y u w',real=True);xi,eta=s.symbols('xi eta',real=True);params=[x,y,u,w];ch=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({x:xi/y,u:1,w:0})for co in row]for row in ch['polynomial_kernel']]);weights=[5,3,4,1,2,3,5,2,3,3,4,1];ell=list(literal['original_coordinate_weights_ell']);new=s.zeros(66,12);out=[]
for j in range(12):
 residues=set()
 for row,(a,b)in enumerate(PAIRS):
  co=s.expand(N[row,j]*y**(weights[a]+weights[b]-6))
  for term in s.Add.make_args(co):
   if term:residues.add(int(term.as_powers_dict().get(y,0))%3)
 assert len(residues)==1,(j,residues);residue=residues.pop()
 if ell[j]is None:ell[j]=(-residue)%3
 assert(ell[j]+residue)%3==0,(j,ell[j],residue)
 for row,(a,b)in enumerate(PAIRS):
  co=s.expand(N[row,j]*y**(weights[a]+weights[b]-6+ell[j]));answer=0
  for term in s.Add.make_args(co):
   if not term:continue
   e=int(term.as_powers_dict().get(y,0));assert e%3==0;answer+=term/y**e*eta**(e//3)
  new[row,j]=s.cancel(answer);assert s.cancel(new[row,j].subs(eta,y**3)-co)==0
 print('CANONICAL_FULL_KERNEL_COLUMN_PASS',j,'u_j=y^ell_j V_j',ell[j],flush=True)
Ncanonical=new
p,q=s.symbols('p q',real=True);N=Ncanonical
values=s.Matrix([xi*(1-p),p+2*q-2,p+q-1,-p-q+1,p/2,(xi-1)*(p+q)+1,p+q+xi-1,p+2*q,p,q,1,0]);ctx=fmpq_mpoly_ctx.get(('xi','eta','p','q'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*values,PAIRS):
 poly=s.Poly(s.cancel(2*eta*co),xi,eta,p,q,domain=s.QQ);co=ctx.from_dict({m:fmpq(str(c))for m,c in poly.terms()});C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
def expr(co):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in co.to_dict().items()},(xi,eta,p,q),domain=s.QQ).as_expr()
P=s.factor(expr(pf(tuple(range(6))))/(2*eta)**3);border=[s.factor(expr(pf(tuple(range(6))+pair))/(2*eta)**4)for pair in itertools.combinations(range(6,12),2)];K0=p*p+4*p*q-2*p+3*q*q-4*q+2;K1=eta*(p+3*q-1)*q*q+1-p-q-xi
plane_P=P;plane_border=border;assert s.cancel(P.subs({p:1,q:0,xi:0})+1)==0
v0=p+3*q-1;t0=1-p-q;assert s.expand(v0*t0-1+K0)==0
# Thus K0=0 gives an invertible rational conic parameter and the proved surface.
def ser(co):return str(s.expand(co)).replace('**','^')
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,capture_output=True,text=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1');cas_results=[]
def run_case(tag,source):
 with tempfile.TemporaryDirectory(prefix='as4-plane-')as folder:
  path=Path(folder)/'input.sing';path.write_text(source);rr=subprocess.run([singular,'-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 assert rr.returncode==0 and 'EXACT_PLANE_CASE_PASS'in rr.stdout and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines()),(tag,rr.stdout,rr.stderr)
 cas_results.append({'tag':tag,'source':source,'output':rr.stdout});print('EXACT_PLANE_CASE_PASS',tag,time.monotonic()-start,flush=True)
pn,pd=plane_P.as_numer_denom();common=[ser(co.as_numer_denom()[0])for co in plane_border]+['h*('+ser(pn)+')-('+ser(pd)+')','t*eta-1'];base='ring R=0,(z,h,t,p,q,xi,eta),dp;short=0;option(redSB);\n';compare='ideal G=slimgb(J);ideal GM=slimgb(M);ideal A=reduce(M,G);ideal B=reduce(J,GM);int i;for(i=1;i<=ncols(A);i++){if(A[i]!=0){ERROR("Model necessity failed");}}for(i=1;i<=ncols(B);i++){if(B[i]!=0){ERROR("Original sufficiency failed");}}';ending='print("EXACT_PLANE_CASE_PASS");print(G);quit;\n'
run_case('u10one_K0_nonzero_only_Ay',base+'ideal J='+','.join(common+['z*('+ser(K0)+')-1'])+';ideal M=xi,p-1,q,h+1,z-1,t*eta-1;'+compare+ending)
run_case('u10one_K0_zero_forces_K1_zero',base+'ideal J='+','.join(common+[ser(K0),'z*('+ser(K1)+')-1'])+';ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("K1 necessity failed");}'+ending)
def top(co,n):return s.Add(*[c*p**a*q**b for(a,b),c in s.Poly(co,p,q).terms()if a+b==n])
Pzero=top(plane_P,3);pn,pd=Pzero.as_numer_denom();common=[ser(top(co,4).as_numer_denom()[0])for co in plane_border]+['h*('+ser(pn)+')-('+ser(pd)+')','t*eta-1'];base='ring R=0,(h,t,p,q,xi,eta),dp;short=0;option(redSB);\n'
run_case('u10zero_qzero_pone_impossible',base+'ideal J='+','.join(common+['p-1','q'])+';ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("Expected unit ideal");}'+ending)
run_case('u10zero_qone_only_boundary',base+'ideal J='+','.join(common+['q-1'])+';ideal M=p+3,eta+4,4*h+1,4*t+1,q-1;'+compare+ending)
v,xi,eta=s.symbols('v xi eta',real=True);eta_expr=4*(v*xi-1)/(v*v+1)**2;N=Ncanonical.subs(eta,eta_expr);pv=-(v*v-2*v+3)/2;qv=(v*v+1)/2;z=v;values=[xi*(z-pv),pv+2*qv-2*z,pv+qv-z,-pv-qv+z,pv/2,(xi-1)*(pv+qv)+z,pv+qv+(xi-1)*z,pv+2*qv,pv,qv,z,s.Integer(0)];K=s.QQ.frac_field(v,xi);C=[[K.zero for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):co=K.from_sympy(s.cancel(co));C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert P==K.from_sympy(-(v-1)**4*(v+1)/2)
for pair in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+pair)
CC=DM(C,(12,12),K);AA=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*AA.inv();assert(CC-graph*AA*graph.transpose()).is_zero_matrix;KC=s.QQ_I.frac_field(v,xi);a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(e)for e in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,eta_expr*b*b+b*c+xi*a*a+a*c]],*[s.I*e for e in WEDGES]);frame=DM.from_Matrix(frame0).convert_to(KC);RR=frame*graph.convert_to(KC);WW=frame*CC.convert_to(KC)*frame.transpose();wd=[co for row in WW.to_list()for co in row];ii=KC.from_sympy(s.I);assert all(wd[RIGHT[j]]+ii*wd[j]==KC.zero for j in range(256));B=GaussianMultivariateFunctionField(v,xi);delta=B.from_sympy((v*v-1)*(v*v+1)*(v*xi-1)).real;audited=[B.from_fraction_field(KC,co)for row in RR.to_list()for co in row]+[B.from_fraction_field(K,co)for row in C for co in row]+[B.from_sympy(eta_expr),B.from_fraction_field(K,1/P)]
for co in audited:
 den=co.den
 while not den.is_constant():
  g=den.gcd(delta);assert not g.is_constant(),str(den);den=den//g
assert s.cancel((eta_expr*(v*v+1)**2+4)/(4*v)-xi)==0
boundary=[s.factor(c.subs(v,0)*2)for c in values];expected=[3*xi,-1,-2,2,s.Rational(-3,2),2-2*xi,-2,-1,-3,1,0,0];assert all(s.cancel(a-b)==0 for a,b in zip(boundary,expected))
report={'status':'PASS_COMPLETE_CONDITIONAL_PLANE_WITH_NORMALIZATION_BOUNDARY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_kernel_coefficient_identities':792,'canonical_kernel_nonzero_entries':sum(bool(c)for c in Ncanonical),'original_coordinate_weights_ell':ell,'frame_weights':weights,'exact_QQ_CAS_cases':cas_results,'singular_version':version.stdout.strip(),'weak_conic':str(K0),'weak_parameter_relation':str(K1),'u10zero_boundary_eta':-4,'u10zero_q1_coordinates':list(map(str,boundary)),'regular_boundary_chart_eta':str(eta_expr),'regular_boundary_chart_P':str(K.to_sympy(P)),'boundary_chart_denominator_audits':len(audited),'boundary_all_closed_A6_lower_bound':88,'generic_growth_dependency':literal['proved_weak_surface'],'only_AS_in_plane':'xi=0; scalar multiples of (0,-1,0,0,1/2,0,0,1,1,0,1,0), eta nonzero; original known Ay with y^3=eta','AS_isomorphism_invariant':'eta=y^3','AS_graded_Aut':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Eight plane conditions remain assumptions; full original zero-chart plane necessity and global classification are open.','The boundary growth bound uses the proved generic H6 from the pinned surface theorem and the fresh regular birational chart, not a new independent all-degree regularity inference.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_COMPLETE_CONDITIONAL_PLANE_WITH_NORMALIZATION_BOUNDARY',time.monotonic()-start,flush=True)
