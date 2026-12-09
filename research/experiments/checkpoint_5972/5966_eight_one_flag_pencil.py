from pathlib import Path
import json,itertools,math,time,sys
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('work/5954_one_flag_eight_Q_model.json'));old=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));zero,one=pc.constant(0),pc.constant(1);L=[fmpq_mpoly(p,old)for p in d['remaining_linears']];rows=[]
for p in L:
 row=[zero]*8
 for ex,c in p.to_dict().items():j=next(j for j in range(8)if ex[j]);row[j]+=pc.from_dict({ex[8:]:c})
 rows.append(row)
piv=[1,2];assert not rows[0][2]and not rows[1][1];free=[j for j in range(8)if j not in piv];D=one
for i,j in enumerate(piv):D=D//D.gcd(rows[i][j])*rows[i][j]
cx=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));X=list(cx.gens()[:8]);k,tau=cx.gens()[8:];z=cx.constant(0)
def emb(p):return cx.from_dict({(0,)*8+ex:c for ex,c in p.to_dict().items()})
images=[None]*8
for i,j in enumerate(free):images[j]=emb(D)*X[i+2]
for i,j in enumerate(piv):images[j]=emb(D//rows[i][j])*(X[i]-sum((emb(rows[i][h])*X[2+free.index(h)]for h in free),z))
def primitive(p):
 if not p:return p
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:8],{})[ex[8:]]=c
 g=zero
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:p//=emb(g)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/gg
Q=[primitive(fmpq_mpoly(p,old).compose(*(images+[k,tau])))for p in d['quadrics']];P=primitive(fmpq_mpoly(d['P'],old).compose(*(images+[k,tau])));mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),2)});wh={e:i for i,e in enumerate(mons)};ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);fc=F.context;fz,fo=F.zero,F.one

def ff(p):return GaussianMultivariateFraction(F,fc.from_dict(p.to_dict()),fc.constant(0),fc.constant(1),False)
def encode(a):assert not a.imag;return{'n':str(a.real),'d':str(a.den)}
def ev(a):
 prime=1009
 def pp(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(e),prime)*pow(9,int(f),prime)for(e,f),c in p.to_dict().items())%prime
 return pp(a.real)*pow(pp(a.den),-1,prime)%prime
R=[]
for p in Q:
 dd=[{}for i in range(21)]
 for ex,c in p.to_dict().items():
  if not ex[0]and not ex[1]:dd[wh[ex[2:8]]][ex[8:]]=c
 R.append([ff(pc.from_dict(v))for v in dd])
mod=[[ev(x)for x in row]for row in R];A,r=nmod_mat([[row[j]for row in mod]for j in range(21)],1009).rref();assert r==10;ids=[next(j for j in range(15)if A[i,j])for i in range(10)];A,r=nmod_mat([mod[j]for j in ids],1009).rref();cols=[next(j for j in range(21)if A[i,j])for i in range(10)];B=[R[j]+[fo if i==h else fz for h in range(10)]for i,j in enumerate(ids)]
for i,col in enumerate(cols):
 hit=next(j for j in range(i,10)if B[j][col]);B[i],B[hit]=B[hit],B[i];dd=B[i][col];B[i]=[a/dd for a in B[i]]
 for j in range(10):
  if i!=j and B[j][col]:cc=B[j][col];B[j]=[a-cc*b for a,b in zip(B[j],B[i])]
 print('ONE_FLAG_QUAD_RESTRICT6_RREF',i,time.monotonic()-st,flush=True)
vanishing=[];relations=[]
for j in range(15):
 if j in ids:continue
 rr=R[j][:];co=[fz]*10
 for i,col in enumerate(cols):
  cc=rr[col];rr=[a-cc*b for a,b in zip(rr,B[i][:21])];co=[a+cc*b for a,b in zip(co,B[i][21:])]
 assert not any(rr);den=fc.constant(1)
 for cc in co:den=den//den.gcd(cc.den)*cc.den
 q=emb(pc.from_dict(den.to_dict()))*Q[j]
 for index,cc in zip(ids,co):q-=emb(pc.from_dict((cc.real*(den//cc.den)).to_dict()))*Q[index]
 q=primitive(q);assert q and not q.compose(z,z,*X[2:],k,tau);vanishing.append(q);relations.append({'source_Q_index':j,'basis':ids,'coefficients':list(map(encode,co))})
assert len(vanishing)==5;ec=fmpq_mpoly_ctx.get(('k','tau','u'));kk,tt,u=ec.gens();ez,eo=ec.constant(0),ec.constant(1);E=[]
for p in vanishing:
 row=[ez]*8
 for ex,c in p.to_dict().items():
  ee=list(ex[:8]);j=0 if ee[0]else 1;assert ee[j];ee[j]-=1;col=next(i for i in range(8)if ee[i]);row[col]+=ec.from_dict({(ex[8],ex[9],1 if j==0 else 0):c})
 E.append(row)
E.append([eo,-u]+[ez]*6)
report={'status':'EXACT_ONE_FLAG_EIGHT_Q_RATIO_PENCIL_INPUT_ONLY','coordinate_D':str(D),'original_eight_images':list(map(str,images)),'adapted_quadrics':list(map(str,Q)),'adapted_P':str(P),'five_vanishing_quadric_relations':relations,'five_quadrics':list(map(str,vanishing)),'matrix_E6x8':[[str(p)for p in row]for row in E],'seconds':time.monotonic()-st};Path('work/5966_eight_one_flag_pencil.json').write_text(json.dumps(report,indent=2)+'\n');print('ONE_FLAG_EIGHT_RATIO_PENCIL_BUILT',time.monotonic()-st,flush=True)
