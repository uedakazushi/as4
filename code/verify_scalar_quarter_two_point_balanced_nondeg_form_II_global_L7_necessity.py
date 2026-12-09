"""First global plane necessity via a nonzero-coordinate contradiction.

All parameter values with y nonzero are retained. The two exact QQ CAS stages
use no inversion of xi and no fixed numerical parameter specialization.
"""
from pathlib import Path
import json,time,sympy as s,sys,itertools,hashlib,subprocess,os,tempfile,shutil
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_global_L7_necessity'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text());assert hashlib.sha256((ROOT/literal['uniform_kernel_dependency']).read_bytes()).hexdigest()==literal['uniform_kernel_dependency_sha256']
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
V=list(s.symbols('v0:11'));p,q,z=V[8:];plane=s.Matrix([xi*(z-p)+V[0],p+2*q-2*z+V[1],p+q-z+V[2],-p-q+z+V[3],(p+V[4])/2,(xi-1)*(p+q)+z+V[5],p+q+(xi-1)*z+V[6],p+2*q+V[7],p,q,z]);T0=plane.jacobian(V);assert s.factor(T0.det())==s.Rational(1,2);L=s.Matrix([[0]*7+[1,-1,-2,0]]);assert L*T0==s.Matrix([[0]*7+[1,0,0,0]])
T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in literal['unimodular_compact_reduction']]);assert T.shape==(11,11)and s.cancel(T.det())==1 and T[7,:]==s.Matrix([[0]*7+[1,0,0,0]])and all(c.free_symbols<={xi}for c in T)
Nred=(Ncanonical[:,:11]*T0*T).applyfunc(s.cancel);assert all(s.degree(c,xi)<=1 for c in Nred if c);nn=native_pfaffians(Nred,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS']
def expr(poly):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in poly.to_dict().items()},V+[xi,eta],domain=s.QQ).as_expr()
def ser_sym(co,variables):
 terms=[]
 for mon,c in s.Poly(co,*variables,domain=s.QQ).terms():terms.append('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(variables,mon)if e))
 return '+'.join(terms)or'0'
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,capture_output=True,text=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1');cases=[]
def run_case(tag,source,marker):
 with tempfile.TemporaryDirectory(prefix='as4-global-L7-')as folder:
  path=Path(folder)/'input.sing';path.write_text(source);rr=subprocess.run([singular,'-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 assert rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and marker in rr.stdout.splitlines(),(tag,rr.stdout,rr.stderr)
 cases.append({'tag':tag,'source':source,'output':rr.stdout});print('GLOBAL_L7_EXACT_QQ_CASE_PASS',tag,time.monotonic()-start,flush=True)
selected=[];generators=[]
for ix,poly in nn['sources']:
 if not poly:continue
 val=int(min(m[7]for m in poly.to_dict()))
 if val<2:continue
 divided=poly//g[7]**val;power=int(min(m[-1]for m in divided.to_dict()));divided=divided//g[-1]**power;co=s.expand(expr(divided).subs(V[7],1));selected.append({'indices':list(ix),'L7_power':val,'eta_power':power,'divided_polynomial':str(co)});generators.append(co)
assert len(selected)==15;target=s.expand(expr(P).subs(V[7],1));allvars=V+[xi,eta];forms=[s.sympify(c,locals={str(v):v for v in allvars})for c in literal['phase1_linear_necessities']];base='ring R=0,(h,t,'+','.join(str(v)for v in allvars if v!=V[7])+'),dp;short=0;option(redSB);\n';source=base+'ideal J='+','.join(ser_sym(c,allvars)for c in generators)+',h*('+ser_sym(target,allvars)+')-1,t*eta-1;ideal G=slimgb(J);ideal M='+','.join(ser_sym(c,allvars)for c in forms)+';ideal A=reduce(M,G);int j;for(j=1;j<=ncols(A);j++){if(A[j]!=0){ERROR("Missing global linear consequence");}}print("EXACT_GLOBAL_L7_FOUR_LINEAR_NECESSITIES_PASS");print(ncols(G));quit;\n';run_case('nonzero_L7_implies_four_linear_forms',source,'EXACT_GLOBAL_L7_FOUR_LINEAR_NECESSITIES_PASS')
vars=[V[k]for k in[0,2,4,5,8,10]]+[xi,eta];
sub={V[7]:1,V[9]:-xi/2,V[1]:(3-xi)/2,V[3]:(2*V[4]+2*V[8]+xi-3)/4,V[6]:(-4*V[10]*xi-2*V[4]-2*V[8]+4*V[10]+xi-4*eta+3)/4};vv=s.Matrix([co.subs(sub)for co in V]);ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)),ordering='lex');C=[[ctx.constant(0)for k in range(12)]for i in range(12)]
for co,(i,k)in zip(Nred*vv,PAIRS):
 pp=s.Poly(s.cancel(eta*co),*vars,domain=s.QQ);v=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][k]=v;C[k][i]=-v
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));sources=[];seen=set();parameter_only=[];constant=[];ee=ctx.gens()[-1]
for ix in itertools.combinations(range(12),8):
 poly=pf(ix)
 if not poly:continue
 power=int(min(m[-1]for m in poly.to_dict()));poly=poly//ee**power;poly=poly/poly.leading_coefficient();key=str(poly)
 if key in seen:continue
 seen.add(key);sources.append((ix,power,poly))
 if all(not any(m[:6])for m in poly.to_dict()):parameter_only.append(key)
 if poly.is_constant():constant.append(key)
assert all(s.expand(c.subs(sub))==0 for c in forms)
assert not constant
def ser_native(poly):
 return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,mon)if e)for mon,c in poly.to_dict().items())or'0'
source='ring R=0,(h,t,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(ser_native(co)for ix,e,co in sources)+',h*('+ser_native(P)+')-1,t*eta-1;ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("Expected global unit ideal");}print("EXACT_GLOBAL_L7_REDUCED_UNIT_PASS");print(G);quit;\n';run_case('all_original_Pfaffians_contradict_Punit',source,'EXACT_GLOBAL_L7_REDUCED_UNIT_PASS')
report={'status':'PASS_GLOBAL_ORIGINAL_L7_PLANE_NECESSITY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_kernel_coefficient_identities':792,'compact_triangular_determinant':'1/2','compact_unimodular_determinant':'1','L7_coordinate_preserved':True,'reduced_kernel_max_xi_degree':1,'normalization':'If L7 nonzero scale the top to L7=1; this preserves P nonzero.','phase1_Pfaffian_generators':selected,'phase1_linear_necessities':literal['phase1_linear_necessities'],'phase2_linear_substitution':{str(v):str(c)for v,c in sub.items()},'phase2_distinct_original_Pfaffians':len(sources),'exact_QQ_CAS_cases':cases,'singular_version':version.stdout.strip(),'conclusion_original_coordinates':'u7-y*u8-2*u9=0 for every original candidate with y!=0,P!=0,u11=0','parameter_inversions':['eta=y^3'], 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['This is one of eight global plane necessities; the other seven and full original zero-chart coverage remain open.','No inversion of xi, no numerical parameter specialization and no PBW/domain/noetherian assumption are used.','Independent audit and novelty research remain open.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_GLOBAL_ORIGINAL_L7_PLANE_NECESSITY',time.monotonic()-start,flush=True)
