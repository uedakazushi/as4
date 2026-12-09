"""Exact characteristic-zero B necessities in QQ[t,v]/(t²-2).

The sixth-root character splits the two-dimensional regular representation
into equal blocks; this computes one block and verifies every coefficient.
"""
import sys,json,gzip,time,itertools,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in data['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];gen=cx.gens();prime=1009
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
def reduce2(q):
 out={}
 for m,c in q.to_dict().items():
  e=int(m[12]);mon=m[:12]+(e%2,);out[mon]=out.get(mon,fmpq(0))+c*2**(e//2)
 return cx.from_dict({m:c for m,c in out.items()if c})
P=reduce2(native['SS']);sources=[];metadata=[]
for ix,q in native['sources']:
 q=reduce2(q)
 if not q:continue
 for j in range(12):
  char=(sum(fw[k]for k in ix)+vc[j])%6
  if char%3!=1:continue
  power=0 if char==1 else 1;qq=reduce2(q*gen[j]*gen[12]**power);constant=next(c for c in qq.to_dict().values()if int(c.numerator)%prime and int(c.denominator)%prime);qq=qq/constant;sources.append(qq);metadata.append({'pfaffian_indices':list(ix),'top_multiplier':j,'parameter_power':power,'QQ_normalization':str(constant)})
bmons=list(itertools.combinations_with_replacement([1,2,8,9],2));targets=[];targetmeta=[]
for i,j in bmons:
 char=(sum(fw[:6])+vc[i]+vc[j])%6;power=0 if char==1 else 1;targets.append(reduce2(P*gen[i]*gen[j]*gen[12]**power));targetmeta.append({'B_monomial':[i,j],'parameter_power':power})
for q in sources+targets:
 assert all((sum(a*b for a,b in zip(vc,m[:12]))+3*m[12])%6==1 for m in q.to_dict())
allpoly=sources+targets;dd=[q.to_dict()for q in allpoly];mons=sorted({m for q in dd for m in q});mi={m:j for j,m in enumerate(mons)}
def row(q,columns=None,modular=True):
 lookup=mi if columns is None else{mons[j]:k for k,j in enumerate(columns)};out=[0]*len(lookup)
 for m,c in q.items():
  if m in lookup:out[lookup[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if modular else c
 return out
E,rank=nmod_mat([row(q)for q in dd],prime).rref();cols=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
ET,rank2=nmod_mat([row(q,cols)for q in dd],prime).transpose().rref();assert rank2==rank;selected=[next(j for j in range(ET.ncols())if ET[k,j])for k in range(rank)];del ET;remaining=[j for j in range(len(targets))if len(sources)+j not in selected];assert len(remaining)==4
print('T2_EXACT_B_QUADRATIC_COEFFICIENT_MATRIX',len(sources),len(mons),rank,'TARGET_DEPENDENCIES',remaining,'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([row(dd[j],cols,False)for j in selected]).transpose();QT=fmpq_mat([row(targets[j].to_dict(),cols,False)for j in remaining]).transpose();solution=QB.solve(QT,algorithm='dixon');assert QB*solution==QT
used=[j for j in selected if j<len(sources)];usedlookup={j:k for k,j in enumerate(used)};joined=[]
for h,targetj in enumerate(remaining):
 answer=cx.constant(0);vec=[fmpq(0)]*(10+len(used));vec[targetj]=fmpq(1)
 for k,j in enumerate(selected):
  c=solution[k,h]
  if not c:continue
  answer+=allpoly[j]*c
  if j<len(sources):vec[10+usedlookup[j]]=c
  else:vec[j-len(sources)]-=c
 assert answer==targets[targetj],('FullOriginalQQtMod2Identity',h);joined.append(vec)
print('T2_ALL_FOUR_ORIGINAL_QQ_T_MOD_T2_IDENTITIES_PASS','SECONDS',time.monotonic()-start,flush=True)
RR,rankq=fmpq_mat(joined).rref();assert rankq==4;quads=[];witnesses=[]
for h in range(4):
 quad=cx.constant(0);terms=[]
 for j,meta in enumerate(targetmeta):
  c=RR[h,j]
  if c:quad+=gen[meta['B_monomial'][0]]*gen[meta['B_monomial'][1]]*gen[12]**meta['parameter_power']*c;terms.append([j,str(c)])
 answer=cx.constant(0);literal=[]
 for k,j in enumerate(used):
  c=RR[h,10+k]
  if c:answer+=sources[j]*c;literal.append([j,str(c)])
 assert answer==reduce2(P*quad),('CanonicalOriginalBIdentity',h);quads.append(terms);witnesses.append(literal);print('CANONICAL_EXACT_T2_B_QUADRIC',h,str(quad),flush=True)
report={'status':'PASS','scope':'FOUR exact original P*Bquadratic necessities in QQ[t,v]/(t²-2), character1 block; multiplication by t covers other character. Not yet entirecandidate classification.','source_metadata':metadata,'target_B_monomials':targetmeta,'quadrics':quads,'original_witnesses':witnesses,'selected_QQ_rank':rank,'QQ_coefficient_monomials':len(mons),'source_count':len(sources),'original_kernel_input_sha256':hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest(),'elapsed_seconds':time.monotonic()-start};raw=json.dumps(report,separators=(',',':')).encode();out=Path('work/2423_binary_T2_exact_B_quadratic_space.json.gz');out.write_bytes(gzip.compress(raw,9,mtime=0));print('PASS EXACT_T2_PURE_B_QUADRATIC_NECESSITIES','BYTES',out.stat().st_size,'SECONDS',time.monotonic()-start,flush=True)
