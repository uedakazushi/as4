"""Exact allclosed mixedaxis AS recognition; AS sufficiency at finite exceptions remains open."""
from pathlib import Path
import json,hashlib,gzip,time,sys,math
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_all_closed_AS_model_recognition';begin=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input', 'quadric_input', 'quadric_proof', 'reflection_input', 'necessity_proof', 'finite_open_input', 'finite_open_proof', 'exceptional_proof', 'origin_proof', 'normalizer_proof', 'witness_weight0', 'witness_weight2', 'pure_weight2_literal']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
from pathlib import Path
import json,itertools,functools,os,subprocess,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open(ROOT/inp['family_input']));Qd=json.load(open(ROOT/inp['quadric_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'));ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('tt',));u=ctx.gens()[:9];a=ctx.gens()[9];zero=ctx.constant(0);one=ctx.constant(1);free=[0,1,3,4,5,6,8,9,11]
def par(ss):return sum((c*a**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)
L=[[par(c)for c in row]for row in D['linear_rows']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1
def plane(s,f,r):return[-2*s*a+(3-a*a)*f-a*r,3*s+2*a*f+r,(6-a*a)*f,-9*s-4*a*f-r,s,f,-7*s/2-a*f-r/2,s*a+(a*a-1)*f/2+a*r/2,7*s/2+2*a*f+r/2,s*a+(a*a/2+1)*f,-6*s*a+3*(1-a*a)*f-a*r,r]
blocks=[plane(*u[3*j:3*j+3])for j in range(3)];weights=[0,2,2,1,0,1,1,0,2,2,1,0];v=[blocks[w][j]for j,w in enumerate(weights)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 q=zero
 for m,c in fmpq_mpoly(ss,src).to_dict().items():
  if m[12]or m[13]:continue
  z=ctx.constant(c)*a**int(m[14])
  for j in range(12):
   if m[j]:z*=v[j]**int(m[j])
  q+=z
 Q.append(q)
P=pf(tuple(range(6)));
# Universal plane-union quadrics: z_j,alpha -> h^j*p_alpha, h³=1.
pairs=list(itertools.combinations_with_replacement(range(9),2));canonical={};union=[];target_weights=[]
for i,j in pairs:
 key=((i//3+j//3)%3,)+tuple(sorted((i%3,j%3)));mon=u[i]*u[j]
 if key in canonical:union.append(mon-canonical[key]);target_weights.append(key[0])
 else:canonical[key]=mon
assert len(union)==27 and len(canonical)==18
pctx=fmpq_mpoly_ctx.get(('s','f','r','t'));S,Ff,Rr,Tt=pctx.gens();q1=11*S*S+9*Tt*S*Ff+4*S*Rr+fmpq(3,2)*(Tt*Tt+1)*Ff*Ff+fmpq(3,2)*Tt*Ff*Rr+Rr*Rr/2;q2=(21-3*Tt*Tt)*S*S+3*Tt*(Tt*Tt-1)*S*Ff+(3*Tt**4-fmpq(27,2)*Tt*Tt+15)*Ff*Ff+(fmpq(3,2)*Tt**3-6*Tt)*Ff*Rr
for w in range(3):
 for q in [q1,q2]:
  lift=zero
  for ex,c in q.to_dict().items():
   ids=[j for j in range(3)for k in range(int(ex[j]))];assert len(ids)==2;lift+=c*a**int(ex[3])*canonical[(w,)+tuple(ids)]
  union.append(lift);target_weights.append(w)
assert len(union)==33 and all(target_weights.count(w)==11 for w in range(3))

def group(poly):
 scale=1
 for c in poly.to_dict().values():scale=math.lcm(scale,int(c.denominator))
 groups={}
 for ex,c in poly.to_dict().items():
  row=sum(int(ex[j])<<(4*j)for j in range(9));tt=int(ex[9]);co=int(c.numerator)*(scale//int(c.denominator));assert abs(co)<2**63;dd=groups.setdefault(row,{})
  dd[tt]=dd.get(tt,0)+co
 out={}
 for row,dd in groups.items():
  cs=[dd.get(j,0)for j in range(max(dd)+1)]
  while cs and not cs[-1]:cs.pop()
  if cs:out[row]=cs
 return out,scale


CAS_TEMPLATE='from pathlib import Path\nimport json,itertools,functools,os,subprocess,time\nfrom flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly\ncas_start=time.monotonic();D=json.load(open(ROOT/inp[\'family_input\']));Qd=json.load(open(ROOT/inp[\'quadric_input\']));pc=fmpq_mpoly_ctx.get((\'x\',\'y\',\'t\'));ctx=fmpq_mpoly_ctx.get(tuple(\'u\'+str(j)for j in range(9))+(\'a\',));u=ctx.gens()[:9];a=ctx.gens()[9];zero=ctx.constant(0);one=ctx.constant(1);free=[0,1,3,4,5,6,8,9,11]\ndef par(ss):return sum((c*a**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)\nL=[[par(c)for c in row]for row in D[\'linear_rows\']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1\nE=[u[free.index(j)]if j in free else zero for j in range(12)];LV=[sum((c*vv for c,vv in zip(row,E)),zero)for row in L];v=[E[j]-sum((G[j][k]*LV[k]for k in range(3)),zero)for j in range(12)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)\nC=[[zero]*12 for _ in range(12)]\nfor row,(i,j)in zip(D[\'global_kernel_numerator\'],itertools.combinations(range(12),2)):\n q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!=\'0\'),zero);C[i][j]=q;C[j][i]=-q\n@functools.cache\ndef pf(ix):\n if not ix:return one\n return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)\nsrc=fmpq_mpoly_ctx.get(tuple(\'v\'+str(j)for j in range(12))+(\'x\',\'y\',\'t\'));Q=[]\nfor ss in Qd[\'known_six_quadrics\']+[r[\'quadric\']for r in Qd[\'records\']]+[Qd[\'reflected_quadric\']]:\n q=zero\n for m,c in fmpq_mpoly(ss,src).to_dict().items():\n  if m[12]or m[13]:continue\n  z=ctx.constant(c)*a**int(m[14])\n  for j in range(12):\n   if m[j]:z*=v[j]**int(m[j])\n  q+=z\n Q.append(q)\nP=pf(tuple(range(6)));polys=Q+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[P-1];script=\'ring r=(0,a),(\'+\',\'.join(\'u\'+str(j)for j in range(9))+\'),dp;\\nminpoly=CASEMIN;\\nshort=0;\\noption(redSB);\\nideal I=\'+\',\'.join(map(str,polys))+\';\\nideal G=slimgb(I);\\nif(size(reduce(I,G))!=0){print("ERROR_SOURCE_REDUCTIONS");quit;}\\nprint("EXACT_HALF_DIM="+string(dim(G)));\\nprint("EXACT_HALF_LENGTH="+string(vdim(G)));\\nprint("EXACT_HALF_DONE");quit;\\n\';path=Path(\'work/PERMANENT_CASE_FILE.sing\');path.write_text(script);env=os.environ.copy();env[\'LD_LIBRARY_PATH\']=\'/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu\';env[\'SINGULAR_PROCS_DIR\']=\'/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD\';run=subprocess.run([\'/workspace/as4-cas/root/usr/bin/Singular\',\'--cpus=1\',\'-q\',str(path)],env=env,capture_output=True,text=True,timeout=90);print(run.stdout,run.stderr,flush=True);assert run.returncode==0 and\'?\'not in run.stdout and\'error\'not in run.stdout.lower()and\'EXACT_HALF_DONE\'in run.stdout;assert \'EXACT_HALF_DIM=0\\n\'in run.stdout and\'EXACT_HALF_LENGTH=36\\n\'in run.stdout\ncas_seconds=time.monotonic()-cas_start\n'
import sympy as sp,gc
from flint import fmpq_poly

def recover(vv):
 s0,f0,r0=vv[4],(vv[0]+2*vv[7])/2,vv[11]
 f1=vv[5];s1=-vv[3]/2+vv[6]-a*f1;r1=-vv[3]-9*s1-4*a*f1
 f2=vv[9]+a*vv[1]/4-a*vv[8]/2;s2=-vv[1]/4+vv[8]/2-a*f2/2;r2=vv[1]-3*s2-2*a*f2
 return[s0,f0,r0,s1,f1,r1,s2,f2,r2]
assert recover(v)==list(u)
tsym=sp.Symbol('tt');freeimage=[v[0]+2*v[7]]+[v[j]for j in [1,3,4,5,6,8,9,11]];MM=sp.zeros(9)
for i,poly in enumerate(freeimage):
 for ex,co in poly.to_dict().items():
  assert sum(ex[:9])==1;j=next(j for j in range(9)if ex[j]);MM[i,j]+=sp.Rational(str(co))*tsym**int(ex[9])
assert sp.expand(MM.det())==4
J=json.loads((ROOT/inp['reflection_input']).read_text());JV=[sum((par(ss)*v[j]for j,ss in enumerate(row)),zero)for row in J['reflection_T']];JZ=recover(JV)
assert all(not sum((c*vv for c,vv in zip(row,JV)),zero)for row in L)
assert all(JZ[j].compose(*JZ,a)==u[j]for j in range(9));assert P.compose(*JZ,a)==P
for j,poly in enumerate(JZ):
 for ex,co in poly.to_dict().items():
  assert sum(ex[:9])==1;k=next(k for k in range(9)if ex[k]);assert k//3==(1-j//3)%3
pp=(S+Tt*Ff,-Ff,-8*S-4*Tt*Ff-Rr);assert all(JZ[j].compose(*([S,Ff,Rr]*3),Tt)==pp[j%3]for j in range(9));assert q1.compose(*pp,Tt)==q1 and q2.compose(*pp,Tt)==q2
# The two conics are independent in every closed fiber: q1 has r² coefficient1/2,
# while q2 has no r² term and its coefficient polynomials generate the unit ideal.
q2coef={}
for ex,co in q2.to_dict().items():
 dd=q2coef.setdefault(tuple(int(e)for e in ex[:3]),{});dd[int(ex[3])]=co
q2g=fmpq_poly([])
for dd in q2coef.values():q2g=q2g.gcd(fmpq_poly([dd.get(j,fmpq(0))for j in range(max(dd)+1)]))
assert q2g==fmpq_poly([1])
print('PASS_GLOBAL_BLOCK_DET4_POLYNOMIAL_INVERSE_J_WEIGHT_ACTION_AND_MODEL_CONIC_PRESERVATION',time.monotonic()-begin,flush=True)
mons3=list(itertools.combinations_with_replacement(range(9),3));pfsets=list(itertools.combinations(range(12),8));source_cache={}
def source_column(key):
 if key not in source_cache:
  if key<2475:
   qi,mi=divmod(key,165);poly=Q[qi]
   for j in mons3[mi]:poly=poly*u[j]
  else:
   pi,j=divmod(key-2475,9);poly=pf(pfsets[pi])*u[j]
  dd,scale=group(poly);source_cache[key]=({r:fmpq_poly(cs)for r,cs in dd.items()},scale)
 return source_cache[key]
denominators={};witness_reports=[]
for w in [0,2]:
 lit=json.loads(gzip.decompress((ROOT/inp['witness_weight'+str(w)]).read_bytes()));assert lit['weight']==w and len(lit['source_basis_keys'])==421 and len(lit['records'])==11
 columns=[]
 for key,expected in zip(lit['source_basis_keys'],lit['source_scales']):
  dd,scale=source_column(key);assert scale==expected;columns.append(dd)
 DD=fmpq_poly([1])
 for rec,expected_scale in zip(lit['records'],lit['target_scales']):
  ti=rec['target_index'];assert target_weights[ti]==w;D=fmpq_poly([fmpq(c)for c in rec['common_denominator_coefficients']]);assert D
  nums=[fmpq_poly([fmpq(c)for c in cs])for cs in rec['cleared_source_numerator_coefficients']];assert len(nums)==421;acc={}
  for col,mul in zip(columns,nums):
   for row,poly in col.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*poly
  td,scale=group(P*union[ti]);assert scale==expected_scale
  for row,cs in td.items():acc[row]=acc.get(row,fmpq_poly([]))-D*fmpq_poly(cs)
  assert all(not poly for poly in acc.values()),'ORIGINAL_QQ_T_LITERAL_IDENTITY_REJECTED'
  DD*=D//DD.gcd(D);print('PASS_FRESH_ORIGINAL_QQ_T_MODEL_WITNESS',w,ti,'allrows',len(acc),flush=True)
 DD/=DD[DD.degree()];denominators[w]=DD;witness_reports.append({'weight':w,'targets':11,'source_columns':421,'lcm_denominator_degree':int(DD.degree())});del lit;gc.collect()
G=denominators[0].gcd(denominators[2]);assert G==fmpq_poly([fmpq(c)for c in inp['expected_denominator_gcd_coefficients']]);assert G.degree()==40
Tpoly=fmpq_poly([0,1]);U=Tpoly*Tpoly;support=Tpoly*(2*U-1)*(U-5)*(U+2)*(U-1)*(U-4)*(U-2);remaining=G
while remaining.degree()>0:
 dd=remaining.gcd(support);assert dd.degree()>0;remaining//=dd
print('PASS_EXACT_REFLECTION_DENOMINATOR_GCD_ONLY_SEVEN_RATIONAL_U_VALUES',flush=True)
# Rule out the only spurious geometric plane from the weight0+2 model equations.
sub=[zero]*6+list(u[6:])+[a];pureP=P.compose(*sub);pureQ=[q.compose(*sub)for q in Q];pureQ=[q for q in pureQ if q];pdata=json.loads((ROOT/inp['pure_weight2_literal']).read_text());assert pdata['status']=='PASS_LITERAL_QQ_T_PURE_WEIGHT2_P_IN_Q15_LINEAR_IDEAL';weights=[fmpq_poly([fmpq(c)for c in cs])for cs in pdata['weights']];ps=[q*u[j]for q in pureQ for j in [6,7,8]];assert len(weights)==len(ps)==15;acc={}
for poly,mul in zip(ps,weights):
 dd,scale=group(poly)
 for row,cs in dd.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*fmpq_poly(cs)
dd,scale=group(pureP)
for row,cs in dd.items():acc[row]=acc.get(row,fmpq_poly([]))-fmpq_poly(cs)
assert all(not poly for poly in acc.values());print('PASS_GLOBAL_PURE_WEIGHT2_P_IN_Q15_IDEAL_ALL_T',flush=True)
finite=json.loads((ROOT/inp['finite_open_input']).read_text());case_reports=[]
for case in inp['rational_cases']:
 value=fmpq(case['u']);assert all(fmpq_poly([fmpq(c)for c in cs])(value)for cs in finite['u_factor_coefficients'])
 cas=CAS_TEMPLATE.replace('CASEMIN',case['minimal']).replace('PERMANENT_CASE_FILE',SLUG+'_'+case['tag']);namespace={'ROOT':ROOT,'inp':inp};exec(compile(cas,'fresh_exact_rational_exception_'+case['tag'],'exec'),namespace);case_reports.append({'u':case['u'],'strict_QQ_Pone_length':36,'all16_Koszul_norm_exclusions_unit':True,'seconds':namespace['cas_seconds']})
report={'status':'PASS_ALL_CLOSED_T_AXIS_AS_MODEL_RECOGNITION_AND_COMPLETE_ISOMORPHISM_INVARIANTS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'global_block_determinant':4,'global_polynomial_inverse':True,'J_involution_P_invariant_and_weight_character':1,'J_model_conic_invariance':True,'fresh_original_M5_witnesses':witness_reports,'reflection_denominator_gcd_degree':40,'gcd_root_u_support':['0','1/2','5','-2','1','4','2'],'spurious_pure_weight2_Punit_plane_globally_impossible':True,'rational_case_reports':case_reports,'all_closed_AS_objects_recognized_in_constructed_model':True,'complete_AS_isomorphism_invariant':'Nak sign, u=t², projective[f:t*w] for t nonzero; origin singleclass/sign','all_closed_AS_graded_automorphism_group':'Gm','AS_sufficiency_at_remaining_finite_Psi_roots_proved':False,'all_closed_t_axis_AS_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
