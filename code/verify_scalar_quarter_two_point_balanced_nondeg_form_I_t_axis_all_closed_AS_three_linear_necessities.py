"""Exact all-closed nonzero t-axis AS linear necessities, with non-AS exceptions."""
from pathlib import Path
import json,gzip,hashlib,itertools,functools,time,math,sys,subprocess,os
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_all_closed_AS_three_linear_necessities';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','necessary_quadric_input','necessary_quadric_proof','reflection_input','reflection_proof','Frobenius_graph_proof','literal_witnesses']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
literal=json.loads(gzip.decompress((ROOT/inp['literal_witnesses']).read_bytes()));records=[];denominators={1:[],2:[]}
D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['necessary_quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));px,py,pt=pc.gens();pz=pc.constant(0);C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));g=C.gens();v=g[:12];t=g[12];zero=C.constant(0);one=C.constant(1)
def par(ss):
 q=fmpq_mpoly(ss,pc).compose(pz,pz,pt);return C.from_dict({(0,)*12+(int(e[2]),):c for e,c in q.to_dict().items()})
CC=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);CC[i][j]=q;CC[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:Q.append(C.from_dict({tuple(int(a)for a in e[:12])+(int(e[14]),):c for e,c in fmpq_mpoly(ss,src).to_dict().items()if not e[12]and not e[13]}))
P=pf(tuple(range(6)));L=[sum((par(ss)*v[j]for j,ss in enumerate(row)if ss!='0'),zero)for row in D['linear_rows']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8))
def group(poly):
 dd={};scale=1
 for e,c in poly.to_dict().items():
  scale=math.lcm(scale,int(c.denominator));row=tuple(int(a)for a in e[:12]);ex=int(e[12]);cs=dd.setdefault(row,{})
  cs[ex]=cs.get(ex,fmpq(0))+c
 out={}
 for row,cs in dd.items():out[row]=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])
 return out,scale

@functools.cache
def source_column(key):
 if key<1170:
  qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*v[i]*v[j]
 else:q=pf(pfsets[key-1170])
 return group(q)
for W in literal['records']:
 acc={};target=P*L[W['target_L_index']]
 for key,ns in zip(W['source_basis_keys'],W['cleared_source_numerator_coefficients']):
  dd,sc=source_column(key);mul=fmpq_poly([fmpq(c)for c in ns])*sc
  for row,p in dd.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*p
 Dq=fmpq_poly([fmpq(c)for c in W['common_denominator_coefficients']]);assert Dq;dd,sc=group(target)
 for row,p in dd.items():acc[row]=acc.get(row,fmpq_poly([]))-Dq*sc*p
 assert all(not p for p in acc.values());denominators[W['weight']].append(Dq);records.append({'kind':W['witness_kind'],'weight':W['weight'],'target_L_index':W['target_L_index'],'source_count':len(W['source_basis_keys']),'denominator_degree':Dq.degree(),'all_original_V_monomial_rows':len(acc)})
 print('PASS_EXACT_ORIGINAL_QQ_T_WITNESS',W['witness_kind'],W['weight'],time.monotonic()-st,flush=True)
for weight,key in [(1,'L2_denominator_gcd_coefficients'),(2,'L1_denominator_gcd_coefficients')]:
 a,b=denominators[weight];gg,ss,tt=a.xgcd(b);assert gg==fmpq_poly([fmpq(c)for c in inp[key]])and ss*a+tt*b==gg
J=json.loads((ROOT/inp['reflection_input']).read_text());Tv=[sum((par(s)*v[k]for k,s in enumerate(row)),zero)for row in J['reflection_T']]
assert P.compose(*Tv,t)==P;assert L[2].compose(*Tv,t)==L[0]/2
assert all(Tv[i].compose(*Tv,t)==v[i]for i in range(12));print('PASS_EXACT_REFLECTION_AND_TWO_DENOMINATOR_GCDS',time.monotonic()-st,flush=True)
# Critical t^2=2: impose only L0,L2, then P=1 and L1 nonzero.
KC=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('a','zzvar'));kg=KC.gens();kv=kg[:12];a,z=kg[12:];kz=KC.constant(0);ko=KC.constant(1);free=[0,1,3,4,5,6,8,9,11]
def kp(ss):
 q=fmpq_mpoly(ss,pc).compose(pz,pz,pt);return KC.from_dict({(0,)*12+(int(e[2]),0):c for e,c in q.to_dict().items()})
sub=[kv[j]if j in free else kz for j in range(12)];delta=ko-a*a;rest=sum((kp(D['linear_rows'][0][j])*kv[j]for j in free if j!=0),kz);sub[7]=-(delta*kv[0]+rest)/4;sub[0]=kv[0]-2*sub[7];sub[2]=-fmpq(3,2)*sum((kp(D['linear_rows'][1][j])*sub[j]for j in range(12)if j!=2),kz)+z;sub[10]=-sum((kp(D['linear_rows'][2][j])*sub[j]for j in range(12)if j!=10),kz)
for j in [0,2]:assert not sum((kp(D['linear_rows'][j][k])*sub[k]for k in range(12)),kz)
assert sum((kp(D['linear_rows'][1][k])*sub[k]for k in range(12)),kz)==fmpq(2,3)*z
@functools.cache
def submon(ex):
 tm=ko
 for j,n in enumerate(ex):
  if n:tm*=sub[j]**n
 return tm
def critical_map(poly):
 out=kz
 for ex,c in poly.to_dict().items():out+=c*a**int(ex[12])*submon(tuple(int(e)for e in ex[:12]))
 dd={}
 for ex,c in out.to_dict().items():
  ee=list(map(int,ex));c*=2**(ee[12]//2);ee[12]%=2;ee=tuple(ee);dd[ee]=dd.get(ee,fmpq(0))+c
 return KC.from_dict(dd)
crit=[critical_map(q)for q in Q]+[critical_map(pf(tuple(range(6))+(i,j)))for i,j in itertools.combinations(range(6,12),2)]+[critical_map(P)-1]
script=['ring r=(0,a),(zzvar,v0,v5,v9,v1,v3,v4,v6,v8,v11,zi),dp;','minpoly=a^2-2;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in crit)+',zi*zzvar-1;','ideal G=slimgb(I);','if(size(reduce(I,G))!=0){print("ERROR_SOURCE_REDUCTIONS");quit;}','print("EXACT_CRITICAL_DIM="+string(dim(G)));','print("EXACT_CRITICAL_LENGTH="+string(vdim(G)));','print("EXACT_CRITICAL_DONE");','quit;'];work=ROOT/'work';work.mkdir(exist_ok=True);sp=work/(SLUG+'_critical.sing');sp.write_text('\n'.join(script)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(sp)],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90);out=run.stdout;assert run.returncode==0 and'?'not in out and'error'not in out.lower()and all(s in out for s in ['EXACT_CRITICAL_DIM=0\n','EXACT_CRITICAL_LENGTH=6\n','EXACT_CRITICAL_DONE']),out
print('PASS_EXACT_CRITICAL_PONE_LENGTH_SIX_NO_LINEAR_ASSUMPTION_L1',time.monotonic()-st,flush=True)
def check_extra(sgn,tsgn):
 class QQ:
  zero=fmpq(0);one=fmpq(1)
  def __call__(self,v):return fmpq(v)
 Q=QQ();G=NativeQuadraticFunctionField(Q,-1);F=NativeQuadraticFunctionField(G,2);Z,O=F.zero,F.one;ii=NativeQuadraticFraction(F,G.generator,G.zero);aa=tsgn*F.generator;ell=(-2+4*sgn*ii)/5;assert 5*ell*ell+4*ell+4==Z
 V=[Z]*12;V[1]=ell;V[2]=3*aa*(3*ell+2)/4;V[8]=O;V[9]=aa*(ell+6)/8
 D=json.loads((ROOT/inp['family_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def ev(ss):
  z=Z
  for ex,c in fmpq_mpoly(ss,pc).to_dict().items():
   if ex[0]or ex[1]:continue
   z+=F(c)*aa**int(ex[2])
  return z
 C=[[Z]*12 for _ in range(12)]
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  q=sum((ev(ss)*V[k]for k,ss in enumerate(row)if ss!='0'),Z);C[i][j]=q;C[j][i]=-q
 @functools.cache
 def pf(ix):
  if not ix:return O
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
 P=pf(tuple(range(6)));assert P
 for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
 LV=[sum((ev(ss)*V[j]for j,ss in enumerate(row)if ss!='0'),Z)for row in D['linear_rows']];assert not LV[0]and not LV[2]and LV[1]
 LL=[[Z]*12 for _ in range(16)];half=O/2
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(6,aa/2),(9,aa/2)]]):
  for row,c in terms:LL[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
 FC=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];W=[co for row in WW for co in row]
 for word in itertools.product(range(4),repeat=4):
  ix=64*word[0]+16*word[1]+4*word[2]+word[3];lw=word[1:]+word[:1];jj=64*lw[0]+16*lw[1]+4*lw[2]+lw[3];assert not W[ix]+ii*W[jj]
 R=[[FC[i][j]for i in range(16)]for j in range(6)]
 def ser(c):return [str(c.a.a),str(c.a.b),str(c.b.a),str(c.b.b)]
 rels=[[(j//4,j%4,c)for j,c in enumerate(row)if c]for row in R];dims,stages=hilbert(rels,F,4);assert dims==inp['critical_hilbert_dimensions'];return {'lambda_sign':sgn,'t_sign':tsgn,'P':ser(P),'L_values':[ser(c)for c in LV],'dimensions':dims,'all15_original_border_Pfaffians_zero':True,'all256_original_cyclic_coefficients_zero':True}
extras=[check_extra(s,t)for s in [1,-1]for t in [1,-1]]
report={'status':'PASS_ALL_NONZERO_T_AXIS_AS_THREE_LINEAR_NECESSITIES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','fresh_original_source_witnesses':records,'L2_gcd':'t^3','L1_gcd':'t^3*(t^2-2)','exact_reflection':'P(Tv)=P(v), L2(Tv)=L0(v)/2, T^2=I','all_nonzero_t_original_Punit_L0_L2_necessary':True,'all_nonzero_t_squared_not_two_original_Punit_L1_necessary':True,'critical_Pone_scheme_length':6,'critical_projective_extra_candidates':2,'critical_extra_candidates_exhausted_by_distinct_six_scaled_points':True,'critical_CAS_input_sha256':hashlib.sha256(sp.read_bytes()).hexdigest(),'critical_CAS_output':out,'critical_extra_original_models':extras,'all_extra_candidates_non_AS_A4':37,'all_nonzero_t_original_AS_threeL_necessary':True,'all_nonzero_t_rank6_Punit_threeL_necessary':False,'candidate_exhaustion_under_threeL_claim':False,'limitations':['t=0 not newly analyzed; existing origin AS classification remains separate.','Rank6/Punit candidates at t^2=2 need not satisfy L1; they are excluded only by the AS growth requirement.','Allclosed t-axis AS candidate exhaustion under threeL, full AS4, independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
