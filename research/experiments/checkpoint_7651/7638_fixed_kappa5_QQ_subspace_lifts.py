from pathlib import Path
import sys,json,time,hashlib,gc
from fractions import Fraction
from math import lcm
from flint import fmpz_mat,fmpz_mpoly_ctx
# Reuse the independently controlled exact lattice transform and full-coordinate rational reconstruction.
h=Path('work/7545_short_rational_quartic_subspace_lattice.py').read_text();exec(h[:h.index('# Independent small rational-subspace fixture')]);start=time.monotonic();prefix=sys.argv[1];paths=sys.argv[2:];assert paths;reports=[json.load(open(p))for p in paths];base=reports[0];d=base['nullity'];assert d>0 and base.get('specialization_kappa')==5;assert not base.get('row_normalization'),'This driver accepts unscaled raw-polynomial covectors only';words=base['word_rows'];monos=base['monomials'];nv=base['variables'];free=base['kernel_canonical_free_coordinate_rows'];M=base['prime'];basis=[dict(c)for c in base['canonical_rref_kernel']];primes=[M]
for D in reports[1:]:
 assert D.get('specialization_kappa')==5 and D['nullity']==d and D['word_rows']==words and D['monomials']==monos and D['kernel_canonical_free_coordinate_rows']==free and not D.get('row_normalization');p=D['prime'];assert p not in primes;inverse=pow(M,-1,p);new=[]
 for a,braw in zip(basis,D['canonical_rref_kernel']):
  b=dict(braw);new.append({i:(a.get(i,0)+M*((b.get(i,0)-a.get(i,0))*inverse%p))%(M*p)for i in set(a)|set(b)})
 basis=new;M*=p;primes.append(p)
assert len(basis)==d and len(free)==d
for j,col in enumerate(basis):assert all(col.get(free[i],0)%M==int(i==j)for i in range(d))
found,metadata=recover(basis,free,nv,M,min(256,max(96,2*d)),7606,10**120);rows=[];rank=0;selected=[]
for c in sorted(found,key=lambda c:(c['max_abs_coefficient'],len(c['coefficients']),c['lattice_row'])):
 row=[]
 for i in free:q=Fraction(c['coefficients'].get(i,0));assert q.denominator==1;row.append(q.numerator)
 newrank=fmpz_mat(rows+[row]).rank()
 if newrank>rank:rows.append(row);selected.append(c);rank=newrank
 if rank==d:break
ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');nm=len(monos);candidates=[]
for c in selected:
 weights=[]
 for i,w in enumerate(words):
  terms=[(tuple(m),Fraction(c['coefficients'].get(i*nm+mb,0)))for mb,m in enumerate(monos)];terms=[(m,q)for m,q in terms if q]
  if not terms:continue
  den=lcm(*(q.denominator for m,q in terms));N=ctx.from_dict({m:int(q*den)for m,q in terms});weights.append(dict(word=w,q=str(Fraction(1,den)),N=str(N),powers=[0]*15))
 candidates.append(dict(lattice_row=c['lattice_row'],weights=weights,max_num_or_den=c['max_abs_coefficient'],global_identity_verification_pending=True))
minor=None if rank!=d else str(fmpz_mat(rows).det());result=dict(status='FIXED_KAPPA5_UNIVARIATE_SUBSPACE_LATTICE_QQ_CANDIDATES_FULL_FIXED_SLICE_CHECKS_PENDING',specialization_kappa=5,degree=base['degree'],variables=nv,word_rows=words,monomials=monos,primes=primes,modulus=str(M),necessary_kernel_dimension=d,candidate_QQ_independent_count=rank,free_coordinate_rows=free,nonzero_full_free_minor_determinant=minor,candidates=candidates,lattice_certificate=metadata,input_kernel_sha256={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in paths},seconds=time.monotonic()-start,scope='Fixed kappa5 univariate QQ[tau] candidates only. Requires exact two-block covector transport and full actual634source+3target identities after kappa5 specialization. No all-kappa relation, new AS unit or classification conclusion.');Path(prefix+'.json').write_text(json.dumps(result,indent=2)+'\n');print('GENERAL_RATIONAL_SUBSPACE_LIFTS',rank,'of',d,'seconds',result['seconds'],flush=True)
