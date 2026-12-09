from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_global_u11zero_complete';deps={'uniform_kernel_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json','proved_global_L7':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_L7_necessity_certificate.json','proved_conditional_plane':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_conditional_plane_complete_certificate.json','proved_y0_axis':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_x_line_complete_certificate.json'};literal={**deps,**{k+'_sha256':hashlib.sha256(Path(v).read_bytes()).hexdigest()for k,v in deps.items()},'scope':'Complete AS classification of the original second-form P-nonzero u11zero chart for all x,y, with a complete candidate cover on y nonzero. The original u11-nonzero chart and global AS4 classification remain open.','original_coordinate_weights_ell':[-2,0,-1,-2,0,-1,-1,1,0,1,0,2],'frame_weights':[5,3,4,1,2,3,5,2,3,3,4,1]};Path('research_inputs/'+slug+'.json').write_text(json.dumps(literal,indent=2)+'\n')
head='''"""Complete the original zero-coordinate chart using global original equations.

The eight plane relations are proved necessary; no candidate plane is assumed.
"""
from pathlib import Path
import json,time,sympy as s,sys,itertools,hashlib,subprocess,os,tempfile,shutil
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
'''+f"SLUG='{slug}'\n"+'''start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_global_L7','proved_conditional_plane','proved_y0_axis']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['proved_global_L7']).read_text())['status']=='PASS_GLOBAL_ORIGINAL_L7_PLANE_NECESSITY'
assert json.loads((ROOT/literal['proved_conditional_plane']).read_text())['status']=='PASS_COMPLETE_CONDITIONAL_PLANE_WITH_NORMALIZATION_BOUNDARY'
assert json.loads((ROOT/literal['proved_y0_axis']).read_text())['status']=='PASS_ENTIRE_FORM_II_X_LINE_CLASSIFICATION'
'''
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_L7_necessity.py').read_text();a=src.index('x,y,u,w=s.symbols');b=src.index('V=list(s.symbols',a);full=src[a:b]
body='''H=list(s.symbols('h0:11'));p,q,z=H[8:];plane=s.Matrix([xi*(z-p)+H[0],p+2*q-2*z+H[1],p+q-z+H[2],-p-q+z+H[3],(p+H[4])/2,(xi-1)*(p+q)+z+H[5],p+q+(xi-1)*z+H[6],p+2*q+H[7],p,q,z]);T0=plane.jacobian(H);assert s.factor(T0.det())==s.Rational(1,2);Nadapt=(Ncanonical[:,:11]*T0).applyfunc(s.cancel)
# Global L7 is a proved dependency, not a new assumption.
Nafter=Nadapt.extract(range(66),list(range(7))+[8,9,10]);nn=native_pfaffians(Nafter,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS'];assert nn['unit_denominator_exponents']==[0,1];S=tuple(range(6));A=nn['pfaffian'](S+(7,8));B0=nn['pfaffian'](S+(7,10));D=nn['pfaffian'](S+(6,7));ee=g[-1];xx=g[-2]
assert 2*A+ee*P*(g[1]+g[4])==0
assert 2*B0+ee*P*g[4]==0
assert 2*D-ee*P*(xx*g[1]-g[2]+g[3]+xx*g[4]-2*g[5])==0
print('THREE_FULL_ORIGINAL_QQ_PFAFFIAN_FACTORIZATIONS_PASS',time.monotonic()-start,flush=True)
# On P/eta units these force L1=L4=0 and L3=L2+2L5.
keep=[0,2,5,6,8,9,10];embedding=s.zeros(11,7)
for k,j in enumerate(keep):embedding[j,k]=1
embedding[3,1]=1;embedding[3,2]=2;N=(Nadapt*embedding).applyfunc(s.cancel);H=list(s.symbols('a0:7'))
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,capture_output=True,text=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1');cases=[]
'''
src=Path('work/2881_global_zero_chart_remaining_cover.py').read_text();a=src.index("for fixed,label in");b=src.index("source='ring R",a);loop=src[a:b];loop=loop.replace("Path('work/2881_", "Path('work/2883_")
ending=''' source='ring R=0,(b,t,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(map(ser,generators))+',b*('+ser(P)+')-1,t*eta-1;ideal G=slimgb(J);if(ncols(G)!=1 || G[1]!=1){ERROR("Expected unit ideal for remaining defect");}print("EXACT_GLOBAL_ZERO_CHART_DEFECT_UNIT_PASS");print(G);quit;\\n'
 with tempfile.TemporaryDirectory(prefix='as4-zero-chart-')as folder:
  path=Path(folder)/'input.sing';path.write_text(source);rr=subprocess.run([singular,'-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 assert rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'EXACT_GLOBAL_ZERO_CHART_DEFECT_UNIT_PASS'in rr.stdout.splitlines(),(label,rr.stdout,rr.stderr)
 cases.append({'defect':label,'original_nonzero_Pfaffians_after_normalization':len(generators),'source':source,'output':rr.stdout});print('GLOBAL_ORIGINAL_ZERO_CHART_DEFECT_CASE_PASS',label,time.monotonic()-start,flush=True)
report={'status':'PASS_COMPLETE_ORIGINAL_FORM_II_U11ZERO_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_kernel_coefficient_identities':792,'proved_global_L7_dependency':literal['proved_global_L7'],'three_original_QQ_Pfaffian_identities':True,'additional_necessary_conditions':['L1=0','L4=0','L3=L2+2*L5'],'remaining_four_global_QQ_nonzero_chart_unit_ideals':cases,'singular_version':version.stdout.strip(),'all_eight_original_plane_conditions_necessary_on_y_nonzero':True,'complete_candidate_cover_dependency':literal['proved_conditional_plane'],'y0_complete_classification_dependency':literal['proved_y0_axis'],'all_AS_in_original_zero_chart':'Exactly the known Ay family at x=0, all y; no AS target for x nonzero.','AS_isomorphism_invariant':'y^3','graded_Aut_y_nonzero':'Gm','graded_Aut_y_zero':'Gm x mu3','weak_candidates':'All main weak candidates and the u10zero/eta=-4 boundary excluded by the pinned all-closed growth proofs.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only original P-nonzero,u11zero chart of the second projection form; all-parameter u11-nonzero coverage and global AS4 classification remain open.','The exact four global ideal replays explicitly depend on Singular4.4.1.','Independent audit and novelty research remain open.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_COMPLETE_ORIGINAL_FORM_II_U11ZERO_AS_CLASSIFICATION',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+full+body+loop.rstrip()+'\n'+ending)
