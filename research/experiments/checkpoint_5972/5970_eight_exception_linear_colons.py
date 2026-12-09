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
 mons2=sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),2)});wh={e:i for i,e in enumerate(mons2)}
 def vec2(p):
  dd=[{}for e in mons2]
  for ex,c in p.to_dict().items():dd[wh[ex[:n]]][ex[n:]]=c
  return[ff(pc.from_dict(co))for co in dd]
 A=list(map(vec2,Q));mod=[[ev(c)for c in row]for row in A];R,qr=nmod_mat([[row[i]for row in mod]for i in range(len(mons2))],1009).rref();ids=[next(j for j in range(15)if R[i,j])for i in range(qr)];R,rr=nmod_mat([mod[j]for j in ids],1009).rref();qcols=[next(j for j in range(len(mons2))if R[i,j])for i in range(qr)];qfree=[j for j in range(len(mons2))if j not in qcols];AR=[A[j]+[o if i==h else z for h in range(qr)]for i,j in enumerate(ids)]
 for i,col in enumerate(qcols):
  hit=next(h for h in range(i,qr)if AR[h][col]);AR[i],AR[hit]=AR[hit],AR[i];dd=AR[i][col];AR[i]=[x/dd for x in AR[i]]
  for h in range(qr):
   if i!=h and AR[h][col]:cc=AR[h][col];AR[h]=[x-cc*y for x,y in zip(AR[h],AR[i])]
 def reduceQ(row):
  row=row[:];lift=[z]*qr
  for i,col in enumerate(qcols):
   cc=row[col];row=[x-cc*y for x,y in zip(row,AR[i][:len(mons2)])];lift=[x+cc*y for x,y in zip(lift,AR[i][len(mons2):])]
  return[row[j]for j in qfree],lift
 for row in A:assert not any(reduceQ(row)[0])
 products=[vec2(M*v)for v in V];BM=[[reduceQ(products[j])[0][i]for j in range(n)]for i in range(len(qfree))];bp=[];ii=0
 for col in range(n):
  hit=next((h for h in range(ii,len(BM))if BM[h][col]),None)
  if hit is None:continue
  BM[ii],BM[hit]=BM[hit],BM[ii];dd=BM[ii][col];BM[ii]=[x/dd for x in BM[ii]]
  for h in range(len(BM)):
   if h!=ii and BM[h][col]:cc=BM[h][col];BM[h]=[x-cc*y for x,y in zip(BM[h],BM[ii])]
  bp.append(col);ii+=1
  if ii==len(BM):break
 bf=[j for j in range(n)if j not in bp];U=[];lifts=[]
 for j in bf:
  row=[z]*n;row[j]=o
  for i,col in enumerate(bp):row[col]=-BM[i][j]
  product=[sum((row[j]*products[j][h]for j in range(n)),z)for h in range(len(mons2))];res,lift=reduceQ(product);assert not any(res);assert all(sum((lift[h]*A[ids[h]][k]for h in range(qr)),z)==product[k]for k in range(len(mons2)));U.append(row);lifts.append(lift)
 assert U;UP=[row[:]for row in U];up=[];ii=0
 for col in range(n):
  hit=next((h for h in range(ii,len(UP))if UP[h][col]),None)
  if hit is None:continue
  UP[ii],UP[hit]=UP[hit],UP[ii];dd=UP[ii][col];UP[ii]=[x/dd for x in UP[ii]]
  for h in range(len(UP)):
   if h!=ii and UP[h][col]:cc=UP[h][col];UP[h]=[x-cc*y for x,y in zip(UP[h],UP[ii])]
  up.append(col);ii+=1
  if ii==len(UP):break
 uf=[j for j in range(n)if j not in up];rc=fmpq_mpoly_ctx.get(tuple('t'+str(j)for j in range(len(uf)))+('k','tau'));RV=list(rc.gens()[:len(uf)]);rz=rc.constant(0);rks,rts=rc.gens()[len(uf):];YY=[[z]*len(uf)for j in range(n)]
 for q,j in enumerate(uf):YY[j][q]=o
 for i,j in enumerate(up):YY[j]=[-UP[i][h]for h in uf]
 LCD=pc.constant(1)
 for row in YY:
  for cc in row:LCD=LCD//LCD.gcd(cc.den)*cc.den
 def re(p):return rc.from_dict({(0,)*len(uf)+ex:c for ex,c in p.to_dict().items()})
 sub2=[sum((re(cc.real*(LCD//cc.den))*v for cc,v in zip(row,RV)),rz)for row in YY];assert not P.compose(*(sub2+[rks,rts]));rec.update(m1_forced_zero_by_pencil=False,quadric_rank=qr,quadric_basis_indices=ids,linear_colon_dimension=len(U),linear_colon_basis=[[enc(cc)for cc in row]for row in U],M_times_colon_lifts=[[enc(cc)for cc in row]for row in lifts],all_quadratic_monomial_rows_checked=len(mons2),P_zero_on_linear_colon_common_space=True,kernel_images=list(map(str,X)),normalized_P=str(P),normalized_m1=str(M));records.append(rec);print('EIGHT_EXCEPTION_LINEAR_COLON_P_M1_PASS',fi,'Qrank',qr,'colon',len(U),'SEC',time.monotonic()-st,flush=True)
Path('work/5970_eight_exception_linear_colons.json').write_text(json.dumps({'status':'PASS_THREE_FINITE_RATIO_EXCEPTIONS_VIA_LINEAR_COLONS_ALL_COEFFICIENTS','records':records,'generic_coefficient_base_only':True,'seconds':time.monotonic()-st},indent=2)+'\n');print('ALL_EIGHT_FINITE_EXCEPTIONS_LINEAR_COLON_QQ_PASS',time.monotonic()-st,flush=True)
