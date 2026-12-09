from pathlib import Path
import json,itertools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5906_conditional_six_free_model.json'));km=json.load(open('work/5935_six_marker_rank_one_pencil.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));z=pc.constant(0);o=pc.constant(1);co=[]
for v in km['K_coefficients']:co.append((fmpq_mpoly(v['n'],pc),fmpq_mpoly(v['d'],pc)))
pv=next(j for j,(n,de)in enumerate(co)if n);assert co[pv]==(o,o);D=o
for n,de in co:D=D//D.gcd(de)*de
cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));W=wc.gens()[:5];zero=wc.constant(0)
def emb(p):return wc.from_dict({(0,)*5+ex:c for ex,c in p.to_dict().items()})
free=[j for j in range(6)if j!=pv];images=[None]*6
for i,j in enumerate(free):images[j]=emb(D)*W[i]
images[pv]=-sum((emb(n*(D//de))*W[free.index(j)]for j,(n,de)in enumerate(co)if j!=pv),zero)
pols=[fmpq_mpoly(p,cx)for p in d['quadrics']+d['Phi33']+[d['P']]];out=[];contents=[]
for p in pols:
 p=p.compose(*(images+list(wc.gens()[5:])));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:5],{})[ex[5:]]=c
 g=z
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:p//=emb(g)
 contents.append(str(g))
 if p:
  den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=gg
 out.append(p)
report={'status':'EXACT_FIVE_VARIABLE_MODEL_CONDITIONAL_ON_PILOT_FIRST3L_AND_PROVED_Q_K','six_pivot':pv,'six_free':free,'D':str(D),'six_images':list(map(str,images)),'quadrics':list(map(str,out[:15])),'Phi33':list(map(str,out[15:48])),'P':str(out[48]),'parameter_contents':contents,'seconds':time.monotonic()-st};Path('work/5936_five_after_quadric_K_model.json').write_text(json.dumps(report,indent=2)+'\n');print('FIVE_MODEL_EXPORTED',time.monotonic()-st,flush=True)
for ka,ta in[(8,9),(27,9),(2,7)]:
 sc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5)));V=list(sc.gens());pol=[p.compose(*(V+[sc.constant(ka),sc.constant(ta)]))for p in out];mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)});wh={e:i for i,e in enumerate(mons)};prime=1009
 def vec(p):
  v=[0]*70
  for ex,c in p.to_dict().items():v[wh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 src=[q*V[i]*V[j]for q in pol[:15]for i in range(5)for j in range(i,5)]+pol[15:48];rank=nmod_mat([vec(p)for p in src],prime).rank();print('FIVE_GF_M4',ka,ta,rank,'HF4',70-rank,flush=True)
 text='ring R=1009,(zz,'+','.join('w'+str(i)for i in range(5))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in pol[:48]if p)+';\npoly P='+str(pol[48])+';\nideal J=I,1-zz*P;\nideal G=slimgb(J);\nprint("FIVE_SAT");size(G);dim(G);G;\nquit;\n';Path('work/5936_five_GF_'+str(ka)+'.sing').write_text(text)
