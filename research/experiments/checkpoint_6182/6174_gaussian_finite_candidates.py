from pathlib import Path
import json,itertools,time,sys,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
sys.path.insert(0,'code')
from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();s=json.load(open('work/6173_gaussian_small_reduction.json'));assert s['final_coordinate_count']==4
mod=fmpq_poly([1,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);one=fmpq_poly([1]);ctx=fmpq_mpoly_ctx.get(('h0','h1','h2','h3','i'))
def parse(text):
 d={}
 for ex,c in fmpq_mpoly(text,ctx).to_dict().items():
  key=tuple(map(int,ex[:4]));d[key]=d.get(key,z)+fmpq_poly([0]*int(ex[4])+[c])
 return {e:c%mod for e,c in d.items()if c%mod}
Q=list(map(parse,s['quadrics']));Phi=list(map(parse,s['original_all495_Pf8']));P=parse(s['P']);top=list(map(parse,s['original12_final_kernel_images']))
chart_c=int(sys.argv[1])if len(sys.argv)>1 else 1
def chart_change(p):
 # New fourth coordinate = old h3 + c*old h2. Original h3 = new h3-c*new h2.
 d={}
 for ex,co in p.items():
  for j in range(ex[3]+1):
   e=(ex[0],ex[1],ex[2]+j,ex[3]-j);d[e]=d.get(e,z)+co*math.comb(ex[3],j)*(-chart_c)**j
 return {e:co%mod for e,co in d.items()if co%mod}
Q=list(map(chart_change,Q));Phi=list(map(chart_change,Phi));P=chart_change(P);top=list(map(chart_change,top))
def add(a,b,scale=one,shift=None):
 d=a.copy()
 for ex,c in b.items():
  e=tuple(x+y for x,y in zip(ex,shift))if shift is not None else ex;v=(d.get(e,z)+scale*c)%mod
  if v:d[e]=v
  elif e in d:del d[e]
 return d
def enc(p):return[[list(e),list(map(str,c.coeffs()))]for e,c in sorted(p.items(),reverse=True)]
def project(p,at):
 d={}
 for e,c in p.items():
  if at or not e[3]:d[e[:3]]=d.get(e[:3],z)+c
 return {e:c%mod for e,c in d.items()if c%mod}
def gb(inputs,label):
 G=[];records=[];pairs=[]
 def div(p):
  p=p.copy();out={};qs=[{}for g in G]
  while p:
   e=max(p);c=p[e];hit=next((j for j,g in enumerate(G)if all(a>=b for a,b in zip(e,max(g)))),None)
   if hit is None:out[e]=c;del p[e];continue
   sh=tuple(a-b for a,b in zip(e,max(G[hit])));qs[hit]=add(qs[hit],{sh:c});p=add(p,G[hit],-c,sh)
  return out,qs
 def insert(p,origin):
  r,qs=div(p)
  if not r:return
  lc=r[max(r)];iv=nf.iv(lc);g={e:c*iv%mod for e,c in r.items()};assert g[max(g)]==one
  for j in range(len(G)):pairs.append((j,len(G)))
  records.append({'origin':origin,'quotients_to_prior_G':list(map(enc,qs)),'normalizing_inverse':list(map(str,iv.coeffs())),'G':enc(g)});G.append(g)
  assert len(G)<70,('GB_SIZE_LIMIT',label)
 for j,p in enumerate(inputs):insert(p,{'original_quadric_index':j})
 k=0
 while k<len(pairs):
  a,b=pairs[k];k+=1;ea,eb=max(G[a]),max(G[b]);lcm=tuple(max(x,y)for x,y in zip(ea,eb));p=add({},G[a],one,tuple(x-y for x,y in zip(lcm,ea)));p=add(p,G[b],-one,tuple(x-y for x,y in zip(lcm,eb)));insert(p,{'S_pair':[a,b]})
  assert k<3000,('PAIR_LIMIT',label)
 # Recheck every pair in final basis, every input, independent of pair-queue state.
 for a,b in itertools.combinations(range(len(G)),2):
  ea,eb=max(G[a]),max(G[b]);lc=tuple(max(x,y)for x,y in zip(ea,eb));p=add({},G[a],one,tuple(x-y for x,y in zip(lc,ea)));p=add(p,G[b],-one,tuple(x-y for x,y in zip(lc,eb)));assert not div(p)[0],(label,'CRITICAL_PAIR',a,b)
 assert all(not div(p)[0]for p in inputs)
 # Reduced monic basis; provenance above proves each original G belongs to original Q.
 reduced=[]
 for j,g in enumerate(G):
  lm=max(g)
  if any(all(a>=b for a,b in zip(lm,max(h)))for k,h in enumerate(G)if k!=j and (max(h)!=lm or k<j)):continue
  # div tail by full monic G: tail has no leading term of itself.
  tail=g.copy();del tail[lm];r,_=div(tail);r[lm]=one;reduced.append(r)
 reduced.sort(key=max,reverse=True)
 print('PASS_GAUSSIAN_NATIVE_GB',label,'G',len(G),'reduced',len(reduced),'pairs',len(G)*(len(G)-1)//2,'seconds',time.monotonic()-st,flush=True)
 return G,reduced,records,div
IG,IR,irec,idiv=gb([project(p,0)for p in Q],'infinity_h3_zero')
pure=[]
for j in range(3):
 ex=next((max(g)for g in IG if max(g)[j]>0 and sum(max(g))==max(g)[j]),None);assert ex is not None,('NO_INFINITY_NILPOTENCE',j);pure.append(ex[j])
AG,AR,arec,adiv=gb([project(p,1)for p in Q],'affine_h3_one')
assert all(not adiv(project(p,1))[0]for p in Phi),'ORIGINAL_PF_DO_NOT_VANISH_MOD_Q'
# Standard monomials and multiplication matrices; choose a separating primitive
# by checking an exact invertible Krylov matrix, not by a sampled eigenvalue test.
LM=[max(g)for g in AR];basis=[(0,0,0)];todo=0
while todo<len(basis):
 e=basis[todo];todo+=1
 for j in range(3):
  ee=tuple(v+int(k==j)for k,v in enumerate(e))
  if ee not in basis and not any(all(a>=b for a,b in zip(ee,lm))for lm in LM):basis.append(ee)
 assert len(basis)<30,'AFFINE_NOT_FINITE'
assert len(basis)==4,basis
where={e:j for j,e in enumerate(basis)}
def vector(p):
 r=adiv(p)[0];assert all(e in where for e in r);return[r.get(e,z)for e in basis]
Ts=[]
for j in range(3):
 columns=[vector({tuple(v+int(k==j)for k,v in enumerate(e)):one})for e in basis]
 Ts.append([[columns[b][a]for b in range(4)]for a in range(4)])
def matmul(A,B):return[[sum((A[a][j]*B[j][b]for j in range(4)),z)%mod for b in range(4)]for a in range(4)]
def vecmul(A,v):return[sum((A[a][j]*v[j]for j in range(4)),z)%mod for a in range(4)]
def realmatrix(A):
 R=fmpq_mat(8,8)
 for a in range(4):
  for b in range(4):
   c=A[a][b];R[2*a,2*b]=c[0];R[2*a,2*b+1]=-c[1];R[2*a+1,2*b]=c[1];R[2*a+1,2*b+1]=c[0]
 return R
for primitive_weights in [(1,1,1),(1,2,3),(1,3,7),(1,5,11)]:
 T=[[sum((w*Ts[j][a][b]for j,w in enumerate(primitive_weights)),z)%mod for b in range(4)]for a in range(4)];vs=[];v=[one,z,z,z]
 for j in range(4):vs.append(v);v=vecmul(T,v)
 K=[[vs[b][a]for b in range(4)]for a in range(4)];KR=realmatrix(K)
 if KR.det():break
else:raise AssertionError('NO_SEPARATING_PRIMITIVE')
degree=4;poly=[z]*5;poly[4]=one;power=[[one if a==b else z for b in range(4)]for a in range(4)];traces=[]
for j in range(1,5):
 power=matmul(power,T);traces.append(sum((power[a][a]for a in range(4)),z)%mod)
 poly[4-j]=-sum((poly[4-j+k]*traces[k-1]for k in range(1,j+1)),z)/j%mod
assert len(nf.gcd(poly,[poly[j]*j for j in range(1,len(poly))]))==1,'UNIVARIATE_NOT_REDUCED'
images=[]
for j in range(3):
 co=vector({tuple(int(k==j)for k in range(3)):one});rhs=fmpq_mat([[v[e]for v in co for e in [0,1]]]).transpose();sol=KR.solve(rhs);images.append(nf.trim([fmpq_poly([sol[2*a,0],sol[2*a+1,0]])for a in range(4)]))
images.append([one])
def ev(p):
 out=[]
 for ex,c in p.items():
  term=[c]
  for v,e in zip(images,ex):
   for _ in range(e):term=nf.mod(nf.mul(term,v),poly)
  out=nf.mod(nf.sub(out,[-c for c in term]),poly)
 return out
assert all(not ev(p)for p in Q+Phi)
PE=ev(P);assert len(nf.gcd(poly,PE))==1,'P_ZERO_AT_SOME_CANDIDATES'
TE=list(map(ev,top))
out={'status':'PASS_EXACT_GAUSSIAN_ORIGINAL_CANDIDATES_EXACTLY_FOUR_REDUCED_PROJECTIVE_POINTS','coefficient_field':'QQ(i),i²=-1,k=i,tau2; both embeddings','coordinate_change_c':chart_c,'infinity_GB_provenance':irec,'infinity_pure_leading_powers':pure,'affine_GB_provenance':arec,'affine_reduced_lex_GB':list(map(enc,AR)),'affine_standard_monomials':basis,'primitive_weights':primitive_weights,'exact_invertible_Krylov_matrix':[[list(map(str,c.coeffs()))for c in row]for row in K],'all_original15Q_and_all495Pf_vanish_in_affine_quotient':True,'coordinate_primitive':'u=weighted sum newh0,newh1,newh2; newh3=1=oldh3+c*oldh2','univariate_polynomial_Gaussian_coefficients':nf.enc(poly),'coordinate_polynomials_Gaussian_coefficients':list(map(nf.enc,images)),'original12_polynomials_Gaussian_coefficients':list(map(nf.enc,TE)),'originalP_polynomial_Gaussian_coefficients':nf.enc(PE),'P_coprime_and_univariate_squarefree':True,'scope':'Allpoints enumerated on full4kernel afteroriginalPunitnecessities. ExactGBwithprovenance fromoriginalQ, ALLcriticalpairs rechecked. Infinityideal haspurepowerleadingterms forcingoriginonly. Punit allfour; all495Pf vanish. NoASjudgement/growth yet.','seconds':time.monotonic()-st}
Path('work/6174_gaussian_four_candidate_RUR.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'degree',degree,'seconds',out['seconds'],flush=True)
