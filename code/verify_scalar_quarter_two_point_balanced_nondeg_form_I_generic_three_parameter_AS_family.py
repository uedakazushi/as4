"""Exact QQ replay for the three-parameter first-form AS construction.

Finite-field interpolation is not used here. Literal input polynomials are checked
against the original cyclic tensor and all fifteen original rank-six Pfaffians.
"""
from pathlib import Path
import functools,hashlib,itertools,json,os,re,shutil,subprocess,sys,time
import sympy as s
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT,Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family'
st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');data=json.loads(ip.read_text())
for key in ['uniform_dependency','normalizer_proof','binary_AS_proof','binary_AS_certificate','binary_AS_input','binary_AS_verifier']:
 assert hashlib.sha256((ROOT/data[key]).read_bytes()).hexdigest()==data[key+'_sha256']
# Fresh all-parameter cyclic identities, including the actual Gaussian frame.
pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=pc.gens();zero=pc.constant(0);one=pc.constant(1);half=fmpq(1,2)
N=[[fmpq_mpoly(c,pc)for c in row]for row in data['global_kernel_numerator']];free=data['compact_free_rows']
assert all(N[free[i]][j]==(one if i==j else zero)for i in range(12)for j in range(12))
frame=[[(1,one*half,0),(4,one*half,0)],[(3,one*half,0),(12,one*half,0)],[(7,one*half,0),(13,one*half,0),(0,-one,0)],[(11,one*half,0),(14,one*half,0)],[(15,one,0),(2,-one*half,0),(8,-one*half,0)],[(5,one,0),(10,one,0),(0,x,0),(2,y*half,0),(8,y*half,0),(6,t*half,0),(9,t*half,0)]]
for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:frame.append([(4*i+j,one,1),(4*j+i,-one,1)])
for col in range(12):
 R=[zero for _ in range(256)];I=[zero for _ in range(256)]
 for row,(i,j)in enumerate(PAIRS):
  co=N[row][col]
  if not co:continue
  for a,aa,pa in frame[i]:
   for b,bb,pb in frame[j]:
    val=co*aa*bb;phase=pa+pb
    if phase==2:val=-val;phase=0
    out=I if phase else R;out[16*a+b]+=val;out[16*b+a]-=val
 assert all(R[RIGHT[j]]-I[j]==zero and I[RIGHT[j]]+R[j]==zero for j in range(256))
a,b,c,d=Y
fresh=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c],(),())
assert fresh['uniform_constraint_rank']==54
N0=s.Matrix([[s.Rational(str(q.to_dict().get((0,0,0),0)))for q in row]for row in N]);assert fresh['kernel']*N0[fresh['free_rows'],:]==N0
print('PASS_FRESH_GENERIC_CYCLIC_RANK54_AND_ALL6144_QQ_COMPONENTS',time.monotonic()-st,flush=True)
# The entire four-dimensional special algebra at h=1,y=t=0.
bc=fmpq_mpoly_ctx.get(('af','kk'),ordering='lex');af,kk=bc.gens();bz=bc.constant(0);bo=bc.constant(1);mods=[af**2-bc.constant(fmpq(7,178**2))*(-71+24*kk),kk**2+5]
def red(q):
 for m in mods:q=q%m
 return q
bf=3*(-17+7*kk)/178;expected=[-6*af,(29+9*kk)/89,-12*af,(91-27*kk)/89,(-20+3*kk)/89,-2*af,-bf,af,bf,-2*af,-6*af,bo]
lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');h,sv,fv,xx,yy,tt=lc.gens();seed_sub=[bo,expected[4],expected[5],bz,bz,bz]
den0=red(fmpq_mpoly(data['auxiliary_denominator'],lc).compose(*seed_sub));assert den0==bc.constant(fmpq(-1,30))
aux=[red(fmpq_mpoly(q,lc).compose(*seed_sub))/fmpq(-1,30)for q in data['auxiliary_numerators']];uu,v7,v9=aux
V=[bz for _ in range(12)];V[4]=expected[4];V[5]=expected[5];V[7]=v7;V[9]=v9;V[1]=2*(-2*V[4]+uu);V[3]=-2*V[4]-2*uu;V[6]=-uu;V[8]=uu;V[11]=bo
for j,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 co=[fmpq_mpoly(q,pc).to_dict().get((0,0,0),0)for q in row];assert co[j];V[j]=-sum((co[k]*V[k]for k in range(12)if k!=j),bz)/co[j]
assert all(not red(v-e)for v,e in zip(V,expected))
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');quads=[fmpq_mpoly(q,qc)for q in data['quadrics']];Q0=[]
sc=fmpq_mpoly_ctx.get(('sv','fv'),ordering='lex');sv0,fv0=sc.gens()
for q in quads:
 Q0.append(q.compose(sv0,fv0,sc.constant(1),sc.constant(0),sc.constant(0)));assert not red(q.compose(V[4],V[5],bo,bz,bz))
assert Q0[0]==11*sv0**2+4*sv0+sc.constant(fmpq(3,2))*fv0**2+sc.constant(fmpq(1,2))
assert Q0[1]==21*sv0**2+15*fv0**2
# Homogeneous leading forms have nonzero resultant; the special fiber is étale.
assert fmpq_mat([[11,fmpq(3,2)],[21,15]]).det()==fmpq(267,2)
mons=list(itertools.product(range(2),range(2)));where={m:i for i,m in enumerate(mons)}
def unit_norm(q):
 M=fmpq_mat(4,4)
 for j,(aa,bb)in enumerate(mons):
  for m,co in red(q*af**aa*kk**bb).to_dict().items():M[where[m],j]=co
 return M.det()
assert unit_norm(V[4]);jac=red((22*V[4]+4)*(30*V[5])-(3*V[5])*(42*V[4]));assert unit_norm(jac)
C0=[[bz for _ in range(12)]for _ in range(12)]
for row,(i,j)in enumerate(PAIRS):C0[i][j]=red(sum((fmpq(str(N0[row,k]))*V[k]for k in range(12)),bz));C0[j][i]=-C0[i][j]
@functools.cache
def pf0(ix):
 if not ix:return bo
 return red(sum(((-1 if j%2==0 else 1)*C0[ix[0]][ix[j]]*pf0(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),bz))
assert unit_norm(pf0(tuple(range(6))))
assert all(not pf0(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2))
print('PASS_FULL4_KNOWN_AS_SEED_ALGEBRA_QUADRICS_ETALENESS_AND_P_UNIT',time.monotonic()-st,flush=True)
# Literal original Pfaffians in QQ(h,y,t)[v4,v5], with no discovery data.
lines=['ring r=(0,hh,y,t),(v4,v5),dp;','option(redSB);','number x=('+data['parameter_x']+');','number den=('+data['auxiliary_denominator']+');']
for j,q in zip(data['auxiliary_coordinates'],data['auxiliary_numerators']):lines.append('poly '+j+'=('+q+')/den;')
lines+=['poly v1=2*hh*((y-2*hh)*v4-t*v5+uu);','poly v3=(y-2*hh)*v4-2*uu;','poly v6=t*v5-uu;','poly v8=hh*uu;','poly v11=1;']
for j,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 terms=['('+q+')*v'+str(k)for k,q in enumerate(row)if k!=j and q!='0'];lines.append('poly v'+str(j)+'=-('+'+'.join(terms)+')/('+row[j]+');')
lines+=['if(v3-y*v4+2*t*v5-2*v6+2*hh*v4!=0){print("ERROR_H_RECOVERY");quit;}','ideal I='+','.join(data['quadrics'])+';','if(size(I)!=2){print("ERROR_INPUT_SIZE");quit;}','ideal G=std(I);','if(vdim(G)!=4){print("ERROR_GENERIC_DIM");quit;}','print("PASS_GENERIC_FINITE4_QUOTIENT");','matrix C[12][12];']
for row,(i,j)in enumerate(PAIRS):
 terms=['('+q+')*v'+str(k)for k,q in enumerate(data['global_kernel_numerator'][row])if q!='0'];lines+=['C['+str(i+1)+','+str(j+1)+']='+('+'.join(terms)or'0')+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 terms=[]
 for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 name='p'+'_'.join(map(str,ix));lines.append('poly '+name+'='+''.join(terms).lstrip('+')+';');return name
lines+=['int bad=0;poly remp;']
for j,tail in enumerate(itertools.combinations(range(6,12),2)):
 name=pf(tuple(range(6))+tail);lines+=['remp=reduce('+name+',G);','if(remp!=0){bad++;print("ERROR_ORIGINAL_PF_'+str(j+1)+'");}else{print("PASS_ORIGINAL_QQ_PF_'+str(j+1)+'");}']
lines+=['if(bad!=0){print("ERROR_PF_COUNT");quit;}','print("PASS_ALL_ORIGINAL_QQ_PF_COMPLETE");','quit;']
work=ROOT/'work'/SLUG;work.mkdir(parents=True,exist_ok=True);source=work/'replay.sing';source.write_text('\n'.join(lines)+'\n')
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
run=subprocess.run([singular,'-q',str(source)],cwd=ROOT,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300);(work/'replay.txt').write_text(run.stdout)
assert run.returncode==0 and '?'not in run.stdout and not re.search(r'error|undefined|not defined',run.stdout,re.I),run.stdout[-2000:]
assert 'PASS_GENERIC_FINITE4_QUOTIENT'in run.stdout and 'PASS_ALL_ORIGINAL_QQ_PF_COMPLETE'in run.stdout
assert sum(line.startswith('PASS_ORIGINAL_QQ_PF_')for line in run.stdout.splitlines())==15
report={'status':'PASS_FORM_I_GENERIC_THREE_PARAMETER_CONSTRUCTED_KOSZUL_AS4_FAMILY','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':data['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','fresh_generic_cyclic_rank':54,'native_original_cyclic_QQ_identities':6144,'global_kernel_free_minor':'1','free_parameters':['h','y','t'],'cubic_cover_degree':3,'relative_two_quadric_cover_degree':4,'full_original_QQ_border_Pfaffians':15,'all_four_closed_special_fibers_match_known_AS_seeds':True,'finite_flat_etale_near_h1_y0_t0':True,'generic_P_unit_by_exact_special_norm':True,'fixed_generic_projection_constructed_AS_classes_per_sign':12,'generic_graded_Aut':'Gm','generic_AS_argument':'FiniteetaleapolarFrobenius14641, all4specialASseeds, degreewisebarsemicontinuity givesallgeometricgenericKoszul branches; cubicbasechange gives12 peroriginalprojection. NoallclosedASclaim.','limitations':['No first-form ambient candidate exhaustion.','No assertion of AS at every closed parameter or a common closed Koszul open.','Full cross-projection within-family isomorphism formulas not yet derived here.','Global AS4 classification, independent audit and novelty remain open.'],'strict_Singular_source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'strict_Singular_stdout_sha256':hashlib.sha256(run.stdout.encode()).hexdigest(),'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
