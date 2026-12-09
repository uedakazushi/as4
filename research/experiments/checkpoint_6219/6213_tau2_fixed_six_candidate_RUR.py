from pathlib import Path
import json,itertools,time,sys,math,gzip
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();s=json.load(open('work/6211_tau2_k2_small.json'));assert s['final_coordinate_count']==5
ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(5)));parse=lambda t:{tuple(map(int,e)):c for e,c in fmpq_mpoly(t,ctx).to_dict().items()};Q=list(map(parse,s['quadrics']));Phi=list(map(parse,s['original_all495_Pf8']));P=parse(s['P']);top=list(map(parse,s['original12_final_kernel_images']));chart_c=int(sys.argv[1])if len(sys.argv)>1 else 1
def add(a,b,scale=fmpq(1),shift=None):
 out=a.copy()
 for e,c in b.items():
  ee=tuple(x+y for x,y in zip(e,shift))if shift is not None else e;v=out.get(ee,fmpq(0))+scale*c
  if v:out[ee]=v
  elif ee in out:del out[ee]
 return out
def mul(a,b):
 out={}
 for e,c in a.items():out=add(out,b,c,e)
 return out
lin={(0,0,0,0,1):fmpq(1)}
for j in range(4):lin[tuple(int(k==j)for k in range(5))]=fmpq(-chart_c)
def change(p):
 out={}
 for ex,c in p.items():
  term={ex[:4]+(0,):c}
  for _ in range(ex[4]):term=mul(term,lin)
  out=add(out,term)
 return out
Q=list(map(change,Q));Phi=list(map(change,Phi));P=change(P);top=list(map(change,top))
quartics=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)})
quadmons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)})
Qsource=[add({},q,fmpq(1),e)for q in Q for e in quadmons];source=Qsource+Phi;prime=1000000007
def residue(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
R,rank=nmod_mat([[residue(p.get(e,fmpq(0)))for p in source]for e in quartics],prime).rref();piv=[next(j for j in range(len(source))if R[i,j])for i in range(rank)];selected_Pf=[j-len(Qsource)for j in piv if j>=len(Qsource)];inputs=Q+[Phi[j]for j in selected_Pf];print('FINITE_EXTRA_PF_SELECTOR_ONLY',selected_Pf,'allquarticrank',rank,flush=True)
def project(p,at):
 d={}
 for e,c in p.items():
  if at or not e[4]:d[e[:4]]=d.get(e[:4],fmpq(0))+c
 return {e:c for e,c in d.items()if c}
def enc(p):return[[list(e),str(c)]for e,c in sorted(p.items(),reverse=True)]
def gb(inputs,label):
 G=[];records=[];pairs=[]
 def div(p):
  p=p.copy();out={};qs=[{}for g in G]
  while p:
   e=max(p);c=p[e];j=next((j for j,g in enumerate(G)if all(a>=b for a,b in zip(e,max(g)))),None)
   if j is None:out[e]=c;del p[e];continue
   shift=tuple(a-b for a,b in zip(e,max(G[j])));qs[j]=add(qs[j],{shift:c});p=add(p,G[j],-c,shift)
  return out,qs
 def insert(p,origin):
  r,qs=div(p)
  if not r:return
  iv=1/r[max(r)];g={e:c*iv for e,c in r.items()};assert g[max(g)]==1
  for j in range(len(G)):pairs.append((j,len(G)))
  records.append({'origin':origin,'prior_basis_quotients':list(map(enc,qs)),'normalizing_inverse':str(iv),'G':enc(g)});G.append(g);assert len(G)<100,('GB_LIMIT',label)
 for j,p in enumerate(inputs):insert(p,{'original_source_index':j})
 i=0
 while i<len(pairs):
  a,b=pairs[i];i+=1;ea,eb=max(G[a]),max(G[b]);lcm=tuple(max(x,y)for x,y in zip(ea,eb));sp=add({},G[a],fmpq(1),tuple(x-y for x,y in zip(lcm,ea)));sp=add(sp,G[b],fmpq(-1),tuple(x-y for x,y in zip(lcm,eb)));insert(sp,{'S_pair':[a,b]});assert i<5000,('PAIR_LIMIT',label)
 for a,b in itertools.combinations(range(len(G)),2):
  ea,eb=max(G[a]),max(G[b]);lc=tuple(max(x,y)for x,y in zip(ea,eb));sp=add({},G[a],fmpq(1),tuple(x-y for x,y in zip(lc,ea)));sp=add(sp,G[b],fmpq(-1),tuple(x-y for x,y in zip(lc,eb)));assert not div(sp)[0],('CRITICAL_PAIR_REJECT',label,a,b)
 assert all(not div(p)[0]for p in inputs)
 LM=[max(g)for g in G];basis=[(0,0,0,0)];todo=0
 while todo<len(basis):
  e=basis[todo];todo+=1
  for j in range(4):
   ee=tuple(v+int(k==j)for k,v in enumerate(e))
   if ee not in basis and not any(all(a>=b for a,b in zip(ee,lm))for lm in LM):basis.append(ee)
  assert len(basis)<80,('QUOTIENT_NOT_FINITE',label)
 print('PASS_NATIVE_QQ_GB',label,'basis',len(G),'stdmons',len(basis),'seconds',time.monotonic()-st,flush=True)
 return G,records,div,basis
IG,irec,idiv,imons=gb([project(q,0)for q in inputs],'infinity')
assert len(imons)<80,'INFINITY_NOT_ZERO_DIMENSIONAL'
AG,arec,adiv,basis=gb([project(q,1)for q in inputs],'affine');assert len(basis)==6,basis
assert all(not adiv(project(p,1))[0]for p in Phi),'PFAFFIANS_NOT_IN_Q_IDEAL'
where={e:j for j,e in enumerate(basis)}
def vec(p):
 r=adiv(p)[0];assert all(e in where for e in r);return[r.get(e,fmpq(0))for e in basis]
Ts=[]
for j in range(4):
 cols=[vec({tuple(v+int(k==j)for k,v in enumerate(e)):fmpq(1)})for e in basis];Ts.append(fmpq_mat([[cols[b][a]for b in range(6)]for a in range(6)]))
for weights in [(1,1,1,1),(1,2,3,4),(2,3,5,7),(1,5,11,17)]:
 T=fmpq_mat(6,6)
 for w,M in zip(weights,Ts):T+=M*w
 K=fmpq_mat(6,6);v=fmpq_mat([[1],[0],[0],[0],[0],[0]])
 for j in range(6):
  for i in range(6):K[i,j]=v[i,0]
  v=T*v
 if K.det():break
else:raise AssertionError('NO_PRIMITIVE_QQ')
f=T.charpoly();assert f.degree()==6 and f.gcd(f.derivative()).degree()==0
images=[]
for j in range(4):
 rhs=fmpq_mat([[c]for c in vec({tuple(int(k==j)for k in range(4)):fmpq(1)})]);v=K.solve(rhs);images.append(fmpq_poly([v[i,0]for i in range(6)]))
images.append(fmpq_poly([1]))
def ev(p):
 out=fmpq_poly([])
 for ex,c in p.items():
  term=fmpq_poly([c])
  for v,e in zip(images,ex):
   if e:term=term*v**int(e)%f
  out=(out+term)%f
 return out
assert all(not ev(p)for p in Q+Phi);PE=ev(P);assert PE.gcd(f).degree()==0
TE=list(map(ev,top));plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];pc=fmpq_mpoly_ctx.get(('k','tau'));plane_gcd=f
for j,row in enumerate(plane):
 residual=TE[j]
 for e,b in zip(row,[4,5,11]):
  den=fmpq_mpoly(e['d'],pc)(fmpq(2),fmpq(2));assert den;co=fmpq_mpoly(e['n'],pc)(fmpq(2),fmpq(2))/den;residual-=co*TE[b]
 plane_gcd=plane_gcd.gcd(residual)
outside,rem=divmod(f,plane_gcd);assert not rem
expected_plane=fmpq_poly([1])
for rr in [fmpq(25,8),fmpq(7,2),fmpq(209,74),fmpq(35,16)]:expected_plane*=fmpq_poly([-rr,1])
expected_extra=fmpq_poly([fmpq(449,85),fmpq(-364,85),1])
assert f==expected_plane*expected_extra and plane_gcd==expected_plane and outside==expected_extra
unit,fac=f.factor();reconstructed=fmpq_poly([unit])
for pp,e in fac:reconstructed*=pp**int(e)
assert reconstructed==f
out={'status':'PASS_FIXED_K2_TAU2_ALL_ORIGINAL_CANDIDATES_EXACTLY_SIX_PROJECTIVE_POINTS','k':'2','tau':'2','selected_original_Pf_indices':selected_Pf,'GB_input_order':'original15Q then selected_original_Pf_indices','chart_linear_form':'oldh4+c*(oldh0+oldh1+oldh2+oldh3)','chart_c':chart_c,'infinity_GB_provenance':irec,'infinity_finite_standard_monomials':imons,'affine_GB_provenance':arec,'affine_standard_monomials':basis,'primitive_weights':weights,'univariate_polynomial':list(map(str,f.coeffs())),'coordinate_polynomials':list(map(lambda p:list(map(str,p.coeffs())),images)),'original12_polynomials':list(map(lambda p:list(map(str,p.coeffs())),TE)),'P_polynomial':list(map(str,PE.coeffs())),'all_original_Q15_and495Pf_zero_and_P_coprime':True,'squarefree':True,'plane_factor':list(map(str,plane_gcd.coeffs())),'plane_degree':plane_gcd.degree(),'outside_factor':list(map(str,outside.coeffs())),'outside_degree':outside.degree(),'factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'scope':'Fixedκ2τ2char0pointclassificationfromnativeoriginalnecessities/GB/infinity/Krylov/RUR. SelectedPf are necessary originalPf, all495Pf then verified zero inquotient. Plane candidatesNONASby768; outsidegrowthpending. Noentirecurveconclusion.','seconds':time.monotonic()-st}
Path('work/6213_tau2_k2_six_candidate_RUR.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k in ['status','plane_degree','outside_degree','outside_factor','factors','seconds']},flush=True)
