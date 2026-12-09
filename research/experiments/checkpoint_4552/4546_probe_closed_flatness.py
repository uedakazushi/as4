from pathlib import Path
import json,functools,itertools,time,sys
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
import sympy as S
st=time.monotonic();raw=json.load(open('work/4528_fresh_discriminant_sources.json'));ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));Qraw=[fmpq_mpoly(s,ctx)for s in raw['Q']];Fraw=[fmpq_mpoly(s,ctx)for s in raw['Pf']];ctx3=fmpq_mpoly_ctx.get(('qq','ss','ff','zz'));q,s,f,z=ctx3.gens();delta=4*q*(q+1);W=[2*delta*f,2*((7*q*q-1)*s+q*q*z),2*q*((5*q*q+6*q-5)*s-q*q*z),delta*s,delta*f,q*((q*q+4*q-3)*s-q*q*z),-(q*q+4*q-3)*s+q*q*z,q*delta*f,delta*z];Q3=[p.compose(q,*W)for p in Qraw];F3=[p.compose(q,*W)for p in Fraw];P3=fmpq_mpoly(raw['P'],ctx).compose(q,*W);Path('work/4546_raw_small_model_sources.json').write_text(json.dumps({'Q':list(map(str,Q3)),'Pf':list(map(str,F3)),'P':str(P3)})+'\n')
def specialize(poly,a,p):
 d={}
 for m,c in poly.to_dict().items():
  num,den=int(c.numerator)%p,int(c.denominator)%p;assert den;co=num*pow(den,-1,p)%p*pow(a,int(m[0]),p)%p;d[m[1:]]=(d.get(m[1:],0)+co)%p
 return {m:c for m,c in d.items()if c}
def profile(Q,F,NV,a,p,last):
 Q=[specialize(q,a,p)for q in Q];F=[specialize(f,a,p)for f in F];dims=[1,NV];mult={1:[{j:1}for j in range(NV)]};records=[]
 @functools.cache
 def image(ex):
  degree=sum(ex)
  if not degree:return {0:1}
  j=max(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;out={}
  for b,c in image(tuple(pre)).items():
   for k,v in mult[degree][NV*b+j].items():out[k]=(out.get(k,0)+c*v)%p
  return {j:c for j,c in out.items()if c}
 for degree in range(2,last+1):
  ncols=NV*dims[-1];rows=[]
  for b in range(dims[degree-2]):
   for i,j in itertools.combinations(range(NV),2):
    row={}
    for k,c in mult[degree-1][NV*b+i].items():row[NV*k+j]=(row.get(NV*k+j,0)+c)%p
    for k,c in mult[degree-1][NV*b+j].items():row[NV*k+i]=(row.get(NV*k+i,0)-c)%p
    row={j:c for j,c in row.items()if c}
    if row:rows.append(row)
  for poly in Q if degree==2 else F if degree==4 else []:
   row={}
   for ex,c in poly.items():
    j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1
    for k,v in image(tuple(pre)).items():row[NV*k+j]=(row.get(NV*k+j,0)+c*v)%p
   row={j:c for j,c in row.items()if c}
   if row:rows.append(row)
  M=nmod_mat([[row.get(j,0)for j in range(ncols)]for row in rows],p);RR,rank=M.rref();piv=[next(j for j in range(ncols)if RR[i,j])for i in range(rank)];free=[j for j in range(ncols)if j not in set(piv)];co=[{}for j in range(ncols)]
  for k,j in enumerate(free):co[j]={k:1}
  for i,j in enumerate(piv):co[j]={k:(-int(RR[i,a]))%p for k,a in enumerate(free)if RR[i,a]}
  CM=nmod_mat([[co[j].get(k,0)for k in range(len(free))]for j in range(ncols)],p);product=M*CM;assert not any(product[i,j]for i in range(len(rows))for j in range(len(free)))
  RT,rt=M.transpose().rref();assert rt==rank;basisrows=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];det=int(nmod_mat([[rows[i].get(j,0)for j in piv]for i in basisrows],p).det());assert det
  mult[degree]=co;dims.append(len(free));records.append({'degree':degree,'source_rows':len(rows),'columns':ncols,'rank':rank,'minor_rows':basisrows,'minor_columns':piv,'minor_determinant':det})
 return {'dimensions':dims,'degree_minors':records}
records=[];factors=json.load(open('work/4542_logged_allclosed_cover_inventory.json'))['reflected_cover_remaining_factors']
for index,g in enumerate(factors):
 coeff=list(map(fmpq,g['coefficients']));degree=len(coeff)-1
 if degree==1 and -coeff[0]/coeff[1]in [fmpq(1),fmpq(-1),fmpq(-2),fmpq(-1,2)]:
  records.append({'factor':g,'status':'KNOWN_EMPTY_AS_STRATUM'});continue
 prime=1000000007
 for attempt in range(30):
  if attempt:prime=int(S.nextprime(prime))
  cc=[int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime for c in coeff];assert cc[-1];roots=nmod_poly(cc,prime).roots()
  if roots:break
 else:raise RuntimeError('No finite field root found')
 a=int(roots[0][0]);large=profile(Qraw,Fraw,9,a,prime,7);small=profile(Q3,F3,3,a,prime,5);rec={'factor':g,'prime':prime,'root':a,'large':large,'small':small,'status':'MODULAR_PROFILE_PROPOSAL_NOT_YET_LOCAL_FLATNESS_CERTIFICATE'};records.append(rec);Path('work/4546_closed_flatness_profiles.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('CLOSED_GF_PROFILE',index,g['coefficients'],'large',large['dimensions'],'small',small['dimensions'],'seconds',time.monotonic()-st,flush=True)
print('DONE',time.monotonic()-st,flush=True)
