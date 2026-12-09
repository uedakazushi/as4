from pathlib import Path
import json,itertools,time,sys,math
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();geom=json.load(open('work/5966_eight_one_flag_pencil.json'));factors=json.load(open('work/5968_eight_ratio_exception_factors.json'));ec=fmpq_mpoly_ctx.get(('k','tau','u'));Es=[[fmpq_mpoly(s,ec)for s in row]for row in geom['matrix_E6x8']];ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);pc=F.context;k,tau=pc.gens();z,o=F.zero,F.one;old=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));records=[]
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
 mons2=[tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),2)];MM=[math.prod((V[j]**int(ex[j])for j in range(n)),start=wc.constant(1))for ex in mons2];sources=[q*m for q in Q for m in MM];mons4=sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),4)});wh={ex:i for i,ex in enumerate(mons4)}
 def vec(p):
  groups=[{}for ex in mons4]
  for ex,c in p.to_dict().items():groups[wh[ex[:n]]][ex[n:]]=c
  return[ff(pc.from_dict(dd))for dd in groups]
 A=list(map(vec,sources));B=vec(target);mod=[[ev(x)for x in row]for row in A];order=sorted(range(len(sources)),key=lambda j:(max((sum(ex[n:])for ex in sources[j].monoms()),default=0),len(sources[j]),j));RR,rr=nmod_mat([[mod[j][i]for j in order]for i in range(len(mons4))],1009).rref();ids=[order[next(j for j in range(len(sources))if RR[i,j])]for i in range(rr)];AR,rr2=nmod_mat([mod[j]for j in ids],1009).rref();assert rr2==rr;eqrows=[next(j for j in range(len(mons4))if AR[i,j])for i in range(rr)];matrix=[[A[j][i]for j in ids]+[B[i]]for i in eqrows];print('EIGHT_EXCEPTION_TARGET_MINOR',fi,rr,'allrows',len(mons4),'SEC',time.monotonic()-st,flush=True)
 for i in range(rr):
  hit=next(j for j in range(i,rr)if matrix[j][i]);matrix[i],matrix[hit]=matrix[hit],matrix[i];dd=matrix[i][i];matrix[i]=[x/dd for x in matrix[i]]
  for h in range(i+1,rr):
   if matrix[h][i]:cc=matrix[h][i];matrix[h]=[a-cc*b for a,b in zip(matrix[h],matrix[i])]
  if i%5==0:print('EIGHT_EXCEPTION_TARGET_PIVOT',fi,i,'SEC',time.monotonic()-st,flush=True)
 Y=[z]*rr
 for i in range(rr-1,-1,-1):Y[i]=matrix[i][-1]-sum((matrix[i][j]*Y[j]for j in range(i+1,rr)),z)
 assert all(sum((A[j][i]*y for j,y in zip(ids,Y)),z)==B[i]for i in range(len(mons4)))
 rec.update(m1_forced_zero_by_pencil=False,degree4_sources_selected=ids,degree4_coefficients=list(map(enc,Y)),all_degree4_rows_checked=len(mons4),identity='P*m1=sum Y*Q*degree2_monomials',kernel_images=list(map(str,X)),normalized_P=str(P),normalized_m1=str(M));records.append(rec);print('EIGHT_EXCEPTION_P_M1_IDENTITY_PASS',fi,'SEC',time.monotonic()-st,flush=True)
Path('work/5969_eight_exceptions_QQ.json').write_text(json.dumps({'status':'PASS_THREE_RATIONAL_RATIO_EXCEPTIONS_PUNIT_FORCE_M1_ZERO_CHAR0','records':records,'all_coefficient_base_generic_only':True,'seconds':time.monotonic()-st},indent=2)+'\n');print('ALL_EIGHT_FINITE_EXCEPTION_QQ_IDENTITIES_PASS',time.monotonic()-st,flush=True)
