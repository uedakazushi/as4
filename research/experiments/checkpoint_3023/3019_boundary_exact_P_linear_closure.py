from pathlib import Path
prefix=Path('work/3014_eta1_three_boundary_points.py').read_text().split("raw=cubes+")[0]
exec(compile(prefix,'original_global17','exec'))
from flint import nmod_mat,fmpq_mat
import itertools,hashlib
point=fmpq(sys.argv[1]if len(sys.argv)>1 else'2');label=str(point).replace('/','over').replace('-','minus');runstem='work/3019_exact_linear_closure_'+label;prime=1009;start=time.monotonic();ctx0=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(12)),ordering='lex');z=ctx0.gens()
def atpoint(p):
 d={}
 for m,c in p.to_dict().items():
  mon=m[:12];d[mon]=d.get(mon,fmpq(0))+c*point**m[-2]
 return ctx0.from_dict(d)
pfs=[atpoint(p)for ix,p in nn['sources']];cs=[atpoint(p)for p in cubes];P=atpoint(nn['SS']);embedding=fmpq_mat(12,12,[int(i==j)for i in range(12)for j in range(12)]);traces=[];status='INCOMPLETE';currentctx=ctx0

def degree_mons(n,d):
 out=[]
 for ix in itertools.combinations_with_replacement(range(n),d):
  m=[0]*n
  for j in ix:m[j]+=1
  out.append(tuple(m))
 return out

def save():
 out={'status':status,'point':[str(point),'1'],'scope':'Original P and S units; only original495Pf and globally valid17cubics. Every extracted P-linear identity checked overQQ.','iterations':traces,'final_embedding':[[str(embedding[i,j])for j in range(embedding.ncols())]for i in range(12)],'remaining_compact_variables':embedding.ncols(),'seconds':time.monotonic()-start};Path(runstem+'.json').write_text(json.dumps(out,indent=2)+'\n');return out
for iteration in range(6):
 n=embedding.ncols();gens=currentctx.gens();assert n==len(gens)
 if not P:status='PASS_EXACT_ORIGINAL_P_IDENTICALLY_ZERO_AFTER_NECESSARY_PLANES';save();print(status,point,iteration,time.monotonic()-start,flush=True);break
 assert all(sum(m)==3 for m in P.monoms());assert all(embedding[11,j]==int(j==n-1)for j in range(n))
 if n==1:
  if any(pfs)or any(cs):status='PASS_EXCLUDED_BY_NONZERO_SINGLE_MONOMIAL_ON_S_UNIT'
  else:
   status='PASS_UNIQUE_ORIGINAL_PROJECTIVE_CANDIDATE'
   rho=s.symbols('rho',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());values=[s.cancel(s.sympify(q,locals={'xi':xi,'eta':eta,'rho':rho}).subs({xi:s.Rational(str(point)),eta:1,rho:s.Rational(-3,2)}))for q in model['coordinates']]
   if point==fmpq(-5,2):assert all(s.Rational(str(embedding[i,0]))==values[i]for i in range(12))
  save();print(status,str(point),time.monotonic()-start,flush=True);break
 mons=degree_mons(n,4);where={m:i for i,m in enumerate(mons)};source=[];desc=[];seen=set()
 for i,p in enumerate(pfs):
  if not p:continue
  co=p.leading_coefficient();q=p/co
  if str(q)not in seen:source.append(q);desc.append(['original_Pf',i,str(co)]);seen.add(str(q))
 for i,p in enumerate(cs):
  if not p:continue
  for j in range(n):
   q=p*gens[j];co=q.leading_coefficient();q=q/co
   if str(q)not in seen:source.append(q);desc.append(['global_cubic_times_variable',i,j,str(co)]);seen.add(str(q))
 dictionaries=[p.to_dict()for p in source];A=nmod_mat(len(source),len(mons),prime);inverses={}
 def modq(c):
  den=int(c.denominator)
  if den not in inverses:inverses[den]=pow(den,-1,prime)
  return int(c.numerator)*inverses[den]%prime
 for i,dd in enumerate(dictionaries):
  for m,c in dd.items():A[i,where[m]]=modq(c)
 E,rank=A.rref();j=0;cols=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  cols.append(j);j+=1
 Et,rankt=A.transpose().rref();assert rank==rankt;j=0;rows=[]
 for i in range(rank):
  while not Et[i,j]:j+=1
  rows.append(j);j+=1
 targets=[P*gens[j]for j in range(n)];td=[p.to_dict()for p in targets];T=nmod_mat([[modq(dd.get(m,fmpq(0)))for m in mons]for dd in td],prime);B=nmod_mat([[int(E[i,j])for j in range(E.ncols())]for i in range(rank)],prime);res=T-nmod_mat([[int(T[i,j])for j in cols]for i in range(n)],prime)*B;nullity=n-res.rank();print('POINT_LINEAR_CLOSURE_GF_READY',str(point),iteration,n,len(source),rank,nullity,time.monotonic()-start,flush=True)
 if not nullity:status='NO_MORE_P_LINEAR_PLANES_IN_CURRENT_DEGREE4_SPAN';save();break
 AA=fmpq_mat([[dictionaries[i].get(mons[j],fmpq(0))for j in cols]for i in rows]);TT=fmpq_mat([[td[k].get(mons[j],fmpq(0))for k in range(n)]for j in cols]);X=AA.transpose().solve(TT,algorithm='dixon');assert AA.transpose()*X==TT;print('POINT_LINEAR_CLOSURE_QQ_DIXON_PASS',iteration,rank,time.monotonic()-start,flush=True)
 full=fmpq_mat([[dictionaries[i].get(m,fmpq(0))for m in mons]for i in rows]);targetQQ=fmpq_mat([[dd.get(m,fmpq(0))for m in mons]for dd in td]);resQQ=targetQQ-X.transpose()*full;aug=fmpq_mat([[resQQ[i,j]for j in range(len(mons))]+[int(i==j)for j in range(n)]for i in range(n)]);RR,arank=aug.rref();assert arank==n;relations=[]
 for i in range(n):
  if all(not RR[i,j]for j in range(len(mons))):relations.append([RR[i,len(mons)+j]for j in range(n)])
 assert len(relations)==nullity;relations=fmpq_mat(relations);L,lr=relations.rref();assert lr==nullity;planes=[];pivotvars=[]
 for i in range(lr):
  lam=[L[i,j]for j in range(n)];weights=[sum((lam[k]*X[j,k]for k in range(n)),fmpq(0))for j in range(rank)];form=sum((lam[k]*gens[k]for k in range(n)),currentctx.constant(0));answer=sum((q*source[rows[j]]for j,q in enumerate(weights)if q),currentctx.constant(0));assert answer==P*form;planes.append({'linear_coefficients':[str(c)for c in lam],'source_witness':[[rows[j],str(q)]for j,q in enumerate(weights)if q]});pivotvars.append(next(j for j,c in enumerate(lam)if c))
 traces.append({'iteration':iteration,'compact_variables':n,'source_descriptors':desc,'source_count':len(source),'source_rank':rank,'plane_count':lr,'planes':planes,'P_polynomial':str(P),'identity_status':'PASS_EXACT_QQ_ALL_P_TIMES_LINEAR_SOURCE_IDENTITIES'});print('POINT_LINEAR_CLOSURE_ALL_QQ_PLANES_PASS',str(point),iteration,lr,pivotvars,time.monotonic()-start,flush=True);save()
 if n-1 in pivotvars:status='PASS_EXACT_NECESSARY_S_ZERO_CONTRADICTS_S_UNIT';save();print(status,point,time.monotonic()-start,flush=True);break
 free=[j for j in range(n)if j not in pivotvars];Esmall=fmpq_mat(n,len(free))
 for k,j in enumerate(free):Esmall[j,k]=1
 for i,j in enumerate(pivotvars):
  for k,f in enumerate(free):Esmall[j,k]=-L[i,f]
 embedding=embedding*Esmall;newctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(len(free))),ordering='lex');newg=newctx.gens();linear=[sum((Esmall[i,j]*newg[j]for j in range(len(free))),newctx.constant(0))for i in range(n)];pfs=[p.compose(*linear)for p in pfs];cs=[p.compose(*linear)for p in cs];P=P.compose(*linear);currentctx=newctx
 if time.monotonic()-start>240:save();break
report=save();print('EXACT_POINT_LINEAR_CLOSURE_FINISHED',report['status'],report['remaining_compact_variables'],report['seconds'],flush=True)
