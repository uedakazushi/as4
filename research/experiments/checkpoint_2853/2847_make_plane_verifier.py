from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_conditional_plane_complete';deps={'uniform_kernel_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json','proved_weak_surface':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_rational_weak_surface_growth_certificate.json','proved_Ay_family':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_y_AS_family_certificate.json'};literal={**deps,**{k+'_sha256':hashlib.sha256(Path(v).read_bytes()).hexdigest()for k,v in deps.items()},'scope':'Assuming the eight displayed plane relations, classify all original P-nonzero,u11-zero candidates on y nonzero, including u10zero; no assertion that the plane relations are necessary in the whole original zero chart.','original_coordinate_weights_ell':[-2,0,-1,-2,0,-1,-1,1,0,1,0,2],'frame_weights':[5,3,4,1,2,3,5,2,3,3,4,1],'plane_relations':['V0+xi*V8-xi*V10','V1-V8-2*V9+2*V10','V2-V8-V9+V10','V3+V8+V9-V10','2*V4-V8','V5-(xi-1)*(V8+V9)-V10','V6-V8-V9-(xi-1)*V10','V7-V8-2*V9']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(literal,indent=2)+'\n')
head='''"""Complete the explicit candidate plane, including its normalization boundary.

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
'''+f"SLUG='{slug}'\n"+'''start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_weak_surface','proved_Ay_family']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
weak_dependency=json.loads((ROOT/literal['proved_weak_surface']).read_text());assert weak_dependency['status']=='PASS_ALL_CLOSED_RATIONAL_WEAK_SURFACE_GROWTH_EXCLUSION'and weak_dependency['H']==[1,4,10,20,35,56,88]
assert json.loads((ROOT/literal['proved_Ay_family']).read_text())['status']=='PASS_ALL_CLOSED_FORM_II_Y_AS_FAMILY'
'''
src=Path('work/2840_canonical_full_kernel.py').read_text();a=src.index('x,y,u,w=s.symbols');b=src.index('data={\'status\':',a);full=src[a:b].replace("Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json')","(ROOT/literal['uniform_kernel_dependency'])");full=full.replace('ell=[-2,0,-1,-2,0,-1,-1,1,0,1,0,None]','ell=list(literal[\'original_coordinate_weights_ell\'])');full+='Ncanonical=new\n'
src=Path('work/2841_canonical_plane_original_pf.py').read_text();a=src.index('values=s.Matrix');b=src.index("print('CANONICAL_ORIGINAL_PLANE_P'",a);plane="p,q=s.symbols('p q',real=True);N=Ncanonical\n"+src[a:b]+'''K0=p*p+4*p*q-2*p+3*q*q-4*q+2;K1=eta*(p+3*q-1)*q*q+1-p-q-xi
plane_P=P;plane_border=border;assert s.cancel(P.subs({p:1,q:0,xi:0})+1)==0
v0=p+3*q-1;t0=1-p-q;assert s.expand(v0*t0-1+K0)==0
# Thus K0=0 gives an invertible rational conic parameter and the proved surface.
'''
cas='''def ser(co):return str(s.expand(co)).replace('**','^')
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,capture_output=True,text=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1');cas_results=[]
def run_case(tag,source):
 with tempfile.TemporaryDirectory(prefix='as4-plane-')as folder:
  path=Path(folder)/'input.sing';path.write_text(source);rr=subprocess.run([singular,'-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 assert rr.returncode==0 and 'EXACT_PLANE_CASE_PASS'in rr.stdout and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines()),(tag,rr.stdout,rr.stderr)
 cas_results.append({'tag':tag,'source':source,'output':rr.stdout});print('EXACT_PLANE_CASE_PASS',tag,time.monotonic()-start,flush=True)
pn,pd=plane_P.as_numer_denom();common=[ser(co.as_numer_denom()[0])for co in plane_border]+['h*('+ser(pn)+')-('+ser(pd)+')','t*eta-1'];base='ring R=0,(z,h,t,p,q,xi,eta),dp;short=0;option(redSB);\\n';compare='ideal G=slimgb(J);ideal GM=slimgb(M);ideal A=reduce(M,G);ideal B=reduce(J,GM);int i;for(i=1;i<=ncols(A);i++){if(A[i]!=0){ERROR("Model necessity failed");}}for(i=1;i<=ncols(B);i++){if(B[i]!=0){ERROR("Original sufficiency failed");}}';ending='print("EXACT_PLANE_CASE_PASS");print(G);quit;\\n'
run_case('u10one_K0_nonzero_only_Ay',base+'ideal J='+','.join(common+['z*('+ser(K0)+')-1'])+';ideal M=xi,p-1,q,h+1,z-1,t*eta-1;'+compare+ending)
run_case('u10one_K0_zero_forces_K1_zero',base+'ideal J='+','.join(common+[ser(K0),'z*('+ser(K1)+')-1'])+';ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("K1 necessity failed");}'+ending)
def top(co,n):return s.Add(*[c*p**a*q**b for(a,b),c in s.Poly(co,p,q).terms()if a+b==n])
Pzero=top(plane_P,3);pn,pd=Pzero.as_numer_denom();common=[ser(top(co,4).as_numer_denom()[0])for co in plane_border]+['h*('+ser(pn)+')-('+ser(pd)+')','t*eta-1'];base='ring R=0,(h,t,p,q,xi,eta),dp;short=0;option(redSB);\\n'
run_case('u10zero_qzero_pone_impossible',base+'ideal J='+','.join(common+['p-1','q'])+';ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("Expected unit ideal");}'+ending)
run_case('u10zero_qone_only_boundary',base+'ideal J='+','.join(common+['q-1'])+';ideal M=p+3,eta+4,4*h+1,4*t+1,q-1;'+compare+ending)
'''
src=Path('work/2845_boundary_growth_extension.py').read_text();a=src.index('v,xi,eta=s.symbols');b=src.index("out={'status':",a);boundary=src[a:b];a=boundary.index("data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());");b=boundary.index('pv=-(v*v',a);boundary=boundary[:a]+"N=Ncanonical.subs(eta,eta_expr);"+boundary[b:]
finish='''report={'status':'PASS_COMPLETE_CONDITIONAL_PLANE_WITH_NORMALIZATION_BOUNDARY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_kernel_coefficient_identities':792,'canonical_kernel_nonzero_entries':sum(bool(c)for c in Ncanonical),'original_coordinate_weights_ell':ell,'frame_weights':weights,'exact_QQ_CAS_cases':cas_results,'singular_version':version.stdout.strip(),'weak_conic':str(K0),'weak_parameter_relation':str(K1),'u10zero_boundary_eta':-4,'u10zero_q1_coordinates':list(map(str,boundary)),'regular_boundary_chart_eta':str(eta_expr),'regular_boundary_chart_P':str(K.to_sympy(P)),'boundary_chart_denominator_audits':len(audited),'boundary_all_closed_A6_lower_bound':88,'generic_growth_dependency':literal['proved_weak_surface'],'only_AS_in_plane':'xi=0; scalar multiples of (0,-1,0,0,1/2,0,0,1,1,0,1,0), eta nonzero; original known Ay with y^3=eta','AS_isomorphism_invariant':'eta=y^3','AS_graded_Aut':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Eight plane conditions remain assumptions; full original zero-chart plane necessity and global classification are open.','The boundary growth bound uses the proved generic H6 from the pinned surface theorem and the fresh regular birational chart, not a new independent all-degree regularity inference.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_COMPLETE_CONDITIONAL_PLANE_WITH_NORMALIZATION_BOUNDARY',time.monotonic()-start,flush=True)
'''
code=head+full+plane+cas+boundary+finish
# The canonical symbols retain the same real assumptions in every stage.
Path('code/verify_'+slug+'.py').write_text(code)
