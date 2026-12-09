from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_global_L7_necessity';dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';red=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());literal={'uniform_kernel_dependency':dep,'uniform_kernel_dependency_sha256':hashlib.sha256(Path(dep).read_bytes()).hexdigest(),'scope':'All original second-form candidates with y nonzero, P nonzero,u11zero, any x. Proves the first of eight missing global plane necessities; not full original zero-chart coverage.','original_coordinate_weights_ell':[-2,0,-1,-2,0,-1,-1,1,0,1,0,2],'frame_weights':[5,3,4,1,2,3,5,2,3,3,4,1],'unimodular_compact_reduction':red['compact_change'],'phase1_linear_necessities':['2*v9+xi','4*v3-2*v4-2*v8-xi+3','2*v1+xi-3','4*v10*xi+2*v4+4*v6+2*v8-4*v10-xi+4*eta-3']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(literal,indent=2)+'\n')
head='''"""First global plane necessity via a nonzero-coordinate contradiction.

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
'''+f"SLUG='{slug}'\n"+'''start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text());assert hashlib.sha256((ROOT/literal['uniform_kernel_dependency']).read_bytes()).hexdigest()==literal['uniform_kernel_dependency_sha256']
'''
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_conditional_plane_complete.py').read_text();a=src.index('x,y,u,w=s.symbols');b=src.index("p,q=s.symbols('p q'",a);full=src[a:b]
body='''V=list(s.symbols('v0:11'));p,q,z=V[8:];plane=s.Matrix([xi*(z-p)+V[0],p+2*q-2*z+V[1],p+q-z+V[2],-p-q+z+V[3],(p+V[4])/2,(xi-1)*(p+q)+z+V[5],p+q+(xi-1)*z+V[6],p+2*q+V[7],p,q,z]);T0=plane.jacobian(V);assert s.factor(T0.det())==s.Rational(1,2);L=s.Matrix([[0]*7+[1,-1,-2,0]]);assert L*T0==s.Matrix([[0]*7+[1,0,0,0]])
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
assert len(selected)==15;target=s.expand(expr(P).subs(V[7],1));allvars=V+[xi,eta];forms=[s.sympify(c,locals={str(v):v for v in allvars})for c in literal['phase1_linear_necessities']];base='ring R=0,(h,t,'+','.join(str(v)for v in allvars if v!=V[7])+'),dp;short=0;option(redSB);\\n';source=base+'ideal J='+','.join(ser_sym(c,allvars)for c in generators)+',h*('+ser_sym(target,allvars)+')-1,t*eta-1;ideal G=slimgb(J);ideal M='+','.join(ser_sym(c,allvars)for c in forms)+';ideal A=reduce(M,G);int j;for(j=1;j<=ncols(A);j++){if(A[j]!=0){ERROR("Missing global linear consequence");}}print("EXACT_GLOBAL_L7_FOUR_LINEAR_NECESSITIES_PASS");print(ncols(G));quit;\\n';run_case('nonzero_L7_implies_four_linear_forms',source,'EXACT_GLOBAL_L7_FOUR_LINEAR_NECESSITIES_PASS')
'''
src=Path('work/2873_L7_chart_linear_reduction.py').read_text();a=src.index("sub={V[7]:");b=src.index("print('L7_LINEAR_SUBSTITUTED_ORIGINAL_PFS'",a);second=src[a:b]
# Reuse the freshly reconstructed Nred, not a saved candidate or old output.
second=second.replace('N*vv','Nred*vv');second='vars=[V[k]for k in[0,2,4,5,8,10]]+[xi,eta];\n'+second;second=second.replace("sub={V[7]:", "sub={V[7]:")
second+='assert all(s.expand(c.subs(sub))==0 for c in forms)\nassert not constant\n'
finish='''def ser_native(poly):
 return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,mon)if e)for mon,c in poly.to_dict().items())or'0'
source='ring R=0,(h,t,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(ser_native(co)for ix,e,co in sources)+',h*('+ser_native(P)+')-1,t*eta-1;ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("Expected global unit ideal");}print("EXACT_GLOBAL_L7_REDUCED_UNIT_PASS");print(G);quit;\\n';run_case('all_original_Pfaffians_contradict_Punit',source,'EXACT_GLOBAL_L7_REDUCED_UNIT_PASS')
report={'status':'PASS_GLOBAL_ORIGINAL_L7_PLANE_NECESSITY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_kernel_coefficient_identities':792,'compact_triangular_determinant':'1/2','compact_unimodular_determinant':'1','L7_coordinate_preserved':True,'reduced_kernel_max_xi_degree':1,'normalization':'If L7 nonzero scale the top to L7=1; this preserves P nonzero.','phase1_Pfaffian_generators':selected,'phase1_linear_necessities':literal['phase1_linear_necessities'],'phase2_linear_substitution':{str(v):str(c)for v,c in sub.items()},'phase2_distinct_original_Pfaffians':len(sources),'exact_QQ_CAS_cases':cases,'singular_version':version.stdout.strip(),'conclusion_original_coordinates':'u7-y*u8-2*u9=0 for every original candidate with y!=0,P!=0,u11=0','parameter_inversions':['eta=y^3'], 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['This is one of eight global plane necessities; the other seven and full original zero-chart coverage remain open.','No inversion of xi, no numerical parameter specialization and no PBW/domain/noetherian assumption are used.','Independent audit and novelty research remain open.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_GLOBAL_ORIGINAL_L7_PLANE_NECESSITY',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+full+body+second+finish)
