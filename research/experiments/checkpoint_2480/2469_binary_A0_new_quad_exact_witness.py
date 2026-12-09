"""Exact P*Qnew original Pf witness modulo t4-25t²+36; no A multiplier."""
import sys,json,gzip,time,itertools,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();ip=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json');data=json.loads(ip.read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in data['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];v=cx.gens();prime=1249;powercache={e:{e:fmpq(1)}for e in range(4)}
def tpowers(e):
 if e not in powercache:
  out={}
  for k,c in tpowers(e-2).items():out[k]=out.get(k,fmpq(0))+25*c
  for k,c in tpowers(e-4).items():out[k]=out.get(k,fmpq(0))-36*c
  powercache[e]={k:c for k,c in out.items()if c}
 return powercache[e]
def reduceA(q):
 out={}
 for m,c in q.to_dict().items():
  for e,a in tpowers(int(m[12])).items():
   mon=m[:12]+(e,);out[mon]=out.get(mon,fmpq(0))+c*a
 return cx.from_dict({m:c for m,c in out.items()if c})
P=reduceA(native['SS']);fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3];sources=[];metadata=[]
for ix,q in native['sources']:
 q=reduceA(q)
 if not q:continue
 for j in range(12):
  char=(sum(fw[k]for k in ix)+vc[j])%6
  if char%3!=1:continue
  parity=0 if char==1 else 1
  for extra in [0,2]:
   power=parity+extra;qq=reduceA(q*v[j]*v[12]**power);co=next(c for c in qq.to_dict().values()if int(c.numerator)%prime and int(c.denominator)%prime);sources.append(qq/co);metadata.append({'pfaffian_indices':list(ix),'top_multiplier':j,'parameter_power':power,'QQ_normalization':str(co)})
T=v[12]**2;B=T*T-23*T+40;D=3*v[1]+2*v[8];ell=2*v[8]-v[1];mu=v[9];Qnew=reduceA(B*ell**2+4*(T-4)*(T-8)*mu**2-(T-4)**3*D**2/4);target=reduceA(P*Qnew);allpoly=sources+[target];dd=[q.to_dict()for q in allpoly];mons=sorted({m for q in dd for m in q});mi={m:j for j,m in enumerate(mons)}
assert all((sum(a*b for a,b in zip(vc,m[:12]))+3*m[12])%6==1 for m in mons)
def row(q,columns=None,modular=True):
 lookup=mi if columns is None else{mons[j]:k for k,j in enumerate(columns)};out=[0]*len(lookup)
 for m,c in q.items():
  if m in lookup:out[lookup[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if modular else c
 return out
print('A0_NEW_QUAD_ORIGINAL_SOURCES_READY',len(sources),'MONOMS',len(mons),'SECONDS',time.monotonic()-start,flush=True)
R,rank=nmod_mat([row(q)for q in dd[:-1]],prime).rref();cols=[next(j for j in range(R.ncols())if R[k,j])for k in range(rank)];tr=row(dd[-1]);rem=nmod_mat([tr],prime)-nmod_mat([[tr[j]for j in cols]+[0]*(len(sources)-rank)],prime)*R;assert all(not c for row0 in rem.tolist()for c in row0),'Qnew notinboundedGFspan';del R,rem
RT,rank2=nmod_mat([row(q,cols)for q in dd[:-1]],prime).transpose().rref();assert rank2==rank;selected=[next(j for j in range(RT.ncols())if RT[k,j])for k in range(rank)];del RT
print('A0_NEW_QUAD_QQ_DIXON_START','RANK',rank,'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([row(dd[j],cols,False)for j in selected]).transpose();QT=fmpq_mat([row(dd[-1],cols,False)]).transpose();solution=QB.solve(QT,algorithm='dixon');assert QB*solution==QT;answer=cx.constant(0);witness=[]
for k,j in enumerate(selected):
 co=solution[k,0]
 if co:answer+=sources[j]*co;witness.append([j,str(co)])
assert answer==target,'AllOriginalQQPolynomialCoefficients'
report={'status':'PASS','scope':'ExactoriginalP*QnewPf8*v_jconstantQQwitness modulo t4-25t²+36; NOAmultiplier. Necessity only, no fullclosedfiber/AS claim.','Qnew':str(Qnew),'formula':'(T²−23T+40)ell²+4(T−4)(T−8)mu²−(T−4)³D²/4','source_metadata':metadata,'witness':witness,'QQ_rank':rank,'QQ_monomials':len(mons),'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'seconds':time.monotonic()-start};out=Path('work/2469_binary_A0_new_quad_exact_witness.json.gz');out.write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS EXACT_A0_NEW_QUAD_ORIGINAL_WITNESS','BYTES',out.stat().st_size,'SECONDS',time.monotonic()-start,flush=True)
