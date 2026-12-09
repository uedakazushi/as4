from pathlib import Path
import json,time,itertools,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5906_conditional_six_free_model.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=cx.gens()[:6];k,tau=cx.gens()[6:];zero=cx.constant(0);images=[fmpq_mpoly(s,cx)for s in d['images']];pc=fmpq_mpoly_ctx.get(('k','tau'))
def primitive(p):
 ds=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=ds;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
lines=[k*images[6]+images[5]-images[4],k*images[1]-(4*k-2)*images[3]+2*images[5],images[2]-(2*k-1)*images[3]-2*images[5]+2*images[4]];contents=[]
for i,p in enumerate(lines):
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:6],{})[ex[6:]]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 assert g;contents.append(str(g));lines[i]=primitive(p//cx.from_dict({(0,)*6+ex:c for ex,c in g.to_dict().items()}))
Q=[fmpq_mpoly(p,cx)for p in d['quadrics']];Phi=[fmpq_mpoly(p,cx)for p in d['Phi33']];P=fmpq_mpoly(d['P'],cx);co,fac=P.factor();factor_info=[{'polynomial':str(p),'multiplicity':int(e),'v_degree':int(max(sum(ex[:6])for ex in p.monoms())),'terms':len(p)}for p,e in fac];gphi=zero
for p in Phi:
 gphi=gphi.gcd(p)
 if gphi==cx.constant(1):break
out={'status':'EXACT_SIX_FREE_MARKER_LINEARS_PROPOSAL_ONLY_FOR_NECESSITY','marker_linears':list(map(str,lines)),'removed_parameter_contents':contents,'P_factorization':factor_info,'Phi33_gcd':str(gphi),'seconds':time.monotonic()-st};Path('work/5907_six_free_marker_tests.json').write_text(json.dumps(out,indent=2)+'\n');print('P_FACTORS',[(p['v_degree'],p['multiplicity'],p['terms'])for p in factor_info],'PhiGCDvdegree',max((sum(ex[:6])for ex in gphi.monoms()),default=-1),'linears',list(map(str,lines)),flush=True)
mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),4)});where={e:i for i,e in enumerate(mons)};sources=[q*V[i]*V[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;targets=[P*p for p in lines];prime=1009
for at in[(8,9),(27,9),(2,7)]:
 def vec(p):
  v=[0]*126
  for ex,c in p.to_dict().items():i=where[ex[:6]];v[i]=(v[i]+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at[0],int(ex[6]),prime)*pow(at[1],int(ex[7]),prime))%prime
  return v
 A=nmod_mat([vec(p)for p in sources],prime);B=nmod_mat([vec(p)for p in sources+targets],prime);L=[]
 for p in lines:
  v=[0]*6
  for ex,c in p.to_dict().items():j=next(i for i in range(6)if ex[i]);v[j]=(v[j]+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at[0],int(ex[6]),prime)*pow(at[1],int(ex[7]),prime))%prime
  L.append(v)
 print('SIX_MARKER_PL_PROFILE',at,'source_rank',A.rank(),'augmented_rank',B.rank(),'linearsrank',nmod_mat(L,prime).rank(),flush=True)
