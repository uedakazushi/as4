from pathlib import Path
import json,itertools,time,sys,math
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();literal=json.load(open('work/5969_eight_exceptions_QQ.json'));geom=json.load(open('work/5966_eight_one_flag_pencil.json'));factors=json.load(open('work/5968_eight_ratio_exception_factors.json'));ec=fmpq_mpoly_ctx.get(('k','tau','u'));Es=[[fmpq_mpoly(s,ec)for s in row]for row in geom['matrix_E6x8']];ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);pc=F.context;k,tau=pc.gens();z,o=F.zero,F.one;old=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));records=[]
def ff(p):return GaussianMultivariateFraction(F,pc.from_dict(p.to_dict()),pc.constant(0),pc.constant(1),False)
def enc(x):assert not x.imag;return{'n':str(x.real),'d':str(x.den)}
def ev(x):
 prime=1009
 def val(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime)*pow(9,int(b),prime)for(a,b),c in p.to_dict().items())%prime
 return val(x.real)*pow(val(x.den),-1,prime)%prime
for fi,item in enumerate([f for f in factors['factors']if f['u_degree']]):
 f=fmpq_mpoly(item['factor'],ec);aa=pc.from_dict({ex[:2]:c for ex,c in f.to_dict().items()if ex[2]==1});bb=pc.from_dict({ex[:2]:c for ex,c in f.to_dict().items()if ex[2]==0});num,den=-bb,aa;assert den;EE=[]
 for row in Es:
  rr=[]
  for p in row:
   cc0=pc.from_dict({ex[:2]:c for ex,c in p.to_dict().items()if ex[2]==0});cc1=pc.from_dict({ex[:2]:c for ex,c in p.to_dict().items()if ex[2]==1});rr.append(ff(cc0*den+cc1*num))
  EE.append(rr)
 original=[row[:]for row in EE];R,rank=nmod_mat([[ev(x)for x in row]for row in EE],1009).rref();pv=[next(j for j in range(8)if R[i,j])for i in range(rank)];free=[j for j in range(8)if j not in pv]
 for i,col in enumerate(pv):
  hit=next(h for h in range(i,6)if EE[h][col]);EE[i],EE[hit]=EE[hit],EE[i];dd=EE[i][col];EE[i]=[x/dd for x in EE[i]]
  for h in range(6):
   if i!=h and EE[h][col]:cc=EE[h][col];EE[h]=[x-cc*y for x,y in zip(EE[h],EE[i])]
 assert all(not any(row)for row in EE[rank:]);n=len(free);XX=[[z]*n for j in range(8)]
 for q,j in enumerate(free):XX[j][q]=o
 for i,j in enumerate(pv):XX[j]=[-EE[i][h]for h in free]
 assert all(not sum((row[j]*XX[j][q]for j in range(8)),z)for row in original for q in range(n));rec={'root_factor':item['factor'],'root_numerator':str(num),'root_denominator':str(den),'pencil_rank':rank,'kernel_dimension':n,'kernel_coefficients':[[enc(x)for x in row]for row in XX]};print('EIGHT_EXCEPTION_KERNEL',fi,'rank',rank,'n',n,'m1zero',not any(XX[1]),'SEC',time.monotonic()-st,flush=True)
 if not any(XX[1]):rec['m1_forced_zero_by_pencil']=True;records.append(rec);continue
 wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(n))+('k','tau'));V=list(wc.gens()[:n]);wk,wt=wc.gens()[n:];wz=wc.constant(0)
 def emb(p):return wc.from_dict({(0,)*n+ex:c for ex,c in p.to_dict().items()})
 columns=[]
 for q in range(n):
  D=pc.constant(1)
  for row in XX:D=D//D.gcd(row[q].den)*row[q].den
  cc=[row[q].real*(D//row[q].den)for row in XX];g=pc.constant(0)
  for p in cc:g=g.gcd(p)
  cc=[p//g for p in cc];columns.append(cc)
 X=[sum((emb(columns[q][j])*V[q]for q in range(n)),wz)for j in range(8)]
 def primitive(p):
  if not p:return p
  dd={}
  for ex,c in p.to_dict().items():dd.setdefault(ex[:n],{})[ex[n:]]=c
  g=pc.constant(0)
  for co in dd.values():g=g.gcd(pc.from_dict(co))
  if g:p//=emb(g)
  LCD=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=LCD;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/gg
 Q=[primitive(fmpq_mpoly(p,old).compose(*(X+[wk,wt])))for p in geom['adapted_quadrics']];P=primitive(fmpq_mpoly(geom['adapted_P'],old).compose(*(X+[wk,wt])));M=primitive(X[1]);assert M;target=P*M
 if not P:rec.update(P_identically_zero_on_kernel=True,m1_forced_zero_by_pencil=False);records.append(rec);continue
 point=literal['records'][fi];assert point['root_factor']==item['factor']and point['pencil_rank']==rank and point['kernel_dimension']==n
 mons2=[tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),2)];MM=[math.prod((V[j]**int(ex[j])for j in range(n)),start=wc.constant(1))for ex in mons2];sources=[q*m for q in Q for m in MM];target=P*M;ids=point['degree4_sources_selected'];Y=point['degree4_coefficients'];assert len(ids)==len(set(ids))==len(Y)and all(0<=j<len(sources)for j in ids);denominators=[fmpq_mpoly(v['d'],pc)for v in Y];numerators=[fmpq_mpoly(v['n'],pc)for v in Y];D=pc.constant(1)
 for dd in denominators:assert dd;D=D//D.gcd(dd)*dd
 N=[nn*(D//dd)for nn,dd in zip(numerators,denominators)];mons4=sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),4)})
 def groups(p):
  out={}
  for ex,c in p.to_dict().items():out.setdefault(ex[:n],{})[ex[n:]]=c
  return{ex:pc.from_dict(dd)for ex,dd in out.items()}
 AA=[groups(sources[j])for j in ids];BB=groups(target);zz=pc.constant(0)
 for ex in mons4:assert sum((col.get(ex,zz)*nn for col,nn in zip(AA,N)),zz)==D*BB.get(ex,zz),('EXCEPTION_INTEGER_ROW_FAILED',fi,ex)
 assert len(mons4)==point['all_degree4_rows_checked'];rec.update(all_degree4_rows_checked=len(mons4),source_count=len(ids),all_parameter_coefficients_checked=True,proof='fresh original Q/P/M1 pullback, pinned rational Y cleared to common polynomial denominator, full coefficient multiplication');records.append(rec);print('FRESH_EIGHT_EXCEPTION_LITERAL_ALLROW_PASS',fi,'rows',len(mons4),'SEC',time.monotonic()-st,flush=True)
Path('work/5974_replay_eight_exception_literals.json').write_text(json.dumps({'status':'PASS_FRESH_ORIGINAL_THREE_EXCEPTION_P_M1_IDENTITIES_FROM_PINNED_LITERALS','records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('ALL_THREE_EXCEPTIONS_FRESH_LITERAL_REPLAY_PASS',time.monotonic()-st,flush=True)
