from pathlib import Path
prefix=Path('work/3130_second_colon49_generic_fiber_rank.py').read_text().split('prime=1000000007;point=(3,5)')[0]
exec(compile(prefix,'stronger_second_colon49_sources','exec'))
from flint import nmod_mpoly_ctx,nmod_mat
import random
prime=1000000007;modctx=nmod_mpoly_ctx.get(tuple(str(x)for x in g),ordering='lex',modulus=prime);mg=modctx.gens();inverses={};base_polys=[];source_normalizations=[]
def modular(p):
 dd={}
 for m,c in p.to_dict().items():
  d=int(c.denominator)
  if d not in inverses:inverses[d]=pow(d,-1,prime)
  z=int(c.numerator)*inverses[d]%prime
  if z:dd[m]=z
 return modctx.from_dict(dd)
for p in sources:
 mon=p.term_content().monoms()[0];ax,ae=map(int,mon[-2:]);p=p//(g[-2]**ax*g[-1]**ae);lc=p.leading_coefficient();p=p/lc;source_normalizations.append([ax,ae,str(lc)]);base_polys.append(modular(p))
assert len(base_polys)==1096
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];P=nn['SS'];mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);D=g[-2]**2-4*g[-1];LL=g[-1]-g[-2]+1;CC=9*g[-1]-2*g[-2]**2-g[-2]+1
multipliers=[(ctx.from_dict({(0,)*12+(a,total-a):1}),['monomial',a,total-a])for total in range(4)for a in range(total+1)]+[(D*LL*CC,['DLC']),(D**2*LL*CC,['D2LC']),(D*LL**2*CC,['DL2C'])]
targetdesc=[(i,label)for i in range(5)for h,label in multipliers];target_polys=[modular(P*f*h)for f in forms for h,label in multipliers];target_linear=[modular(f*h)for f in forms for h,label in multipliers];assert len(target_polys)==65
source_shifts=[(0,0),(1,0),(0,1)];ns=3*len(base_polys);ncols=ns+len(target_polys);universe=set()
for p in base_polys:
 for m in p.monoms():
  for ax,ae in source_shifts:universe.add(m[:-2]+(m[-2]+ax,m[-1]+ae))
for p in target_polys:universe.update(p.monoms())
groups={}
for m in universe:groups.setdefault(m[:12],[]).append(m)
rng=random.Random(20261031);sample=set()
for cp,ms in sorted(groups.items()):
 ms.sort(key=lambda m:(sum(m[-2:]),m[-2:]));sample.update(ms[:2]);tail=ms[2:]
 if tail:sample.add(tail[rng.randrange(len(tail))])
print('ADAPTIVE49_MATRIX_UNIVERSE_READY',len(universe),len(sample),ncols,sum(len(p)for p in base_polys),time.monotonic()-start,flush=True)
validated=[];passes=[];report={}
def persist(status):
 report.update(status=status,prime=prime,source_count=len(base_polys),source_affine_multiples=ns,target_count=len(target_polys),all_coefficient_rows=len(universe),source_normalizations=source_normalizations,target_descriptors=targetdesc,passes=passes,validated_relations=validated,seconds=time.monotonic()-start,limitations='All verified relations are over finiteGF. No QQ identity, no allclosedparameter classification claimed. Every accepted vector is checked in the FULL native polynomial ring; sampled row rank alone never proves membership.');Path('work/3131_second_colon49_adaptive_probe.json').write_text(json.dumps(report,indent=2)+'\n')
for passno in range(3):
 mons=sorted(sample);where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),ncols,prime)
 for j,p in enumerate(base_polys):
  for m,c in p.to_dict().items():
   for k,(ax,ae)in enumerate(source_shifts):
    mm=m[:-2]+(m[-2]+ax,m[-1]+ae);row=where.get(mm)
    if row is not None:A[row,3*j+k]=int(c)
 for j,p in enumerate(target_polys):
  for m,c in p.to_dict().items():
   row=where.get(m)
   if row is not None:A[row,ns+j]=int(c)
 print('ADAPTIVE49_MATRIX_READY',passno,len(mons),ncols,time.monotonic()-start,flush=True);R,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  pc.append(j);j+=1
 free=[j for j in range(ns,ncols)if j not in pc];passes.append({'pass':passno,'rows':len(mons),'rank':rank,'target_free_columns':free});print('ADAPTIVE49_RREF_DONE',passno,rank,len(free),time.monotonic()-start,flush=True)
 if not free:persist('GF_BOUNDED_NO_TARGET_DEPENDENCY_ON_SAMPLED_ROWS');break
 # Prefer first candidates from different Phi groups and from known-unit multipliers.
 chosen=[]
 for i in range(5):
  ff=[j for j in free if targetdesc[j-ns][0]==i];unit=[j for j in ff if targetdesc[j-ns][1][0]!='monomial']
  if ff:chosen.append((unit or ff)[0])
 if not chosen:chosen=free[:5]
 violations=set()
 for jj in chosen:
  weights={jj:1}
  for i,col in enumerate(pc):
   if R[i,jj]:weights[col]=(-int(R[i,jj]))%prime
  # Reconstruct all ambient coefficients natively, not just the sampled minor.
  answer=modctx.constant(0);lin=modctx.constant(0)
  for h,p in enumerate(base_polys):
   a,b,c=(weights.get(3*h+k,0)for k in range(3))
   if a or b or c:answer=answer+p*(a+b*mg[-2]+c*mg[-1])
  for h,p in enumerate(target_polys):
   a=weights.get(ns+h,0)
   if a:answer=answer+a*p;lin=lin+a*target_linear[h]
  if not answer:
   assert lin;entry={'free_column':jj,'linear_form':str(lin),'weights':[[h,int(a)]for h,a in sorted(weights.items())]};validated.append(entry);print('FULL_NATIVE_GF49_RELATION_PASS',jj,targetdesc[jj-ns],len(lin),time.monotonic()-start,flush=True)
  else:
   bad=sorted(answer.monoms(),key=lambda m:(sum(m[-2:]),m))
   violations.update(bad[:200]);print('SAMPLED_GF_RELATION_REJECTED',jj,len(answer),time.monotonic()-start,flush=True)
 persist('GF_FULL_NATIVE_RELATIONS_PASS_NOT_QQ_PROOF'if validated else'GF_SAMPLED_POSITIVES_REJECTED_NO_PROOF')
 if validated or not violations or time.monotonic()-start>165:break
 sample.update(violations);del R,A
print('ADAPTIVE49_PROBE_DONE',report['status'],len(validated),time.monotonic()-start,flush=True)
