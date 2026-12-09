"""Positive finite-field minors for formal local Cramer lifts; not zero membership tests."""
from pathlib import Path
import functools,itertools
from flint import fmpq_mpoly_ctx,nmod_mat

def raw_small_sources(data):
 ctx=fmpq_mpoly_ctx.get(('qq','ss','ff','zz'));q,s,f,z=ctx.gens();delta=4*q*(q+1);W=[2*delta*f,2*((7*q*q-1)*s+q*q*z),2*q*((5*q*q+6*q-5)*s-q*q*z),delta*s,delta*f,q*((q*q+4*q-3)*s-q*q*z),-(q*q+4*q-3)*s+q*q*z,q*delta*f,delta*z]
 return {'context':ctx,'Q':[p.compose(q,*W)for p in data['Q']],'Pf':[p.compose(q,*W)for p in data['Pf']],'P':data['P'].compose(q,*W),'W':W}

def specialize(poly,a,p):
 d={}
 for m,c in poly.to_dict().items():
  num,den=int(c.numerator)%p,int(c.denominator)%p;assert den;co=num*pow(den,-1,p)%p*pow(a,int(m[0]),p)%p;d[m[1:]]=(d.get(m[1:],0)+co)%p
 return {m:c for m,c in d.items()if c}
def verify_point_profile(Q,F,NV,a,p,last):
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
  ncols=NV*dims[-1];rows=[];labels=[]
  for b in range(dims[degree-2]):
   for i,j in itertools.combinations(range(NV),2):
    row={}
    for k,c in mult[degree-1][NV*b+i].items():row[NV*k+j]=(row.get(NV*k+j,0)+c)%p
    for k,c in mult[degree-1][NV*b+j].items():row[NV*k+i]=(row.get(NV*k+i,0)-c)%p
    row={j:c for j,c in row.items()if c}
    if row:rows.append(row);labels.append(["comm",b,i,j])
  for gi,poly in enumerate(Q if degree==2 else F if degree==4 else []):
   row={}
   for ex,c in poly.items():
    j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1
    for k,v in image(tuple(pre)).items():row[NV*k+j]=(row.get(NV*k+j,0)+c*v)%p
   row={j:c for j,c in row.items()if c}
   if row:rows.append(row);labels.append(["generator",degree,gi])
  M=nmod_mat([[row.get(j,0)for j in range(ncols)]for row in rows],p);RR,rank=M.rref();piv=[next(j for j in range(ncols)if RR[i,j])for i in range(rank)];free=[j for j in range(ncols)if j not in set(piv)];co=[{}for j in range(ncols)]
  for k,j in enumerate(free):co[j]={k:1}
  for i,j in enumerate(piv):co[j]={k:(-int(RR[i,a]))%p for k,a in enumerate(free)if RR[i,a]}
  CM=nmod_mat([[co[j].get(k,0)for k in range(len(free))]for j in range(ncols)],p);product=M*CM;assert not any(product[i,j]for i in range(len(rows))for j in range(len(free)))
  RT,rt=M.transpose().rref();assert rt==rank;basisrows=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];det=int(nmod_mat([[rows[i].get(j,0)for j in piv]for i in basisrows],p).det());assert det
  mult[degree]=co;dims.append(len(free));records.append({'degree':degree,'source_rows':len(rows),'columns':ncols,'rank':rank,'minor_rows':basisrows,'minor_columns':piv,'minor_determinant':det,'formal_minor_row_labels':[labels[j]for j in basisrows]})
 return {'dimensions':dims,'degree_minors':records}
