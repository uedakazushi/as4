from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,nmod_poly
st=time.monotonic();r=json.load(open('work/4783_tzero_exception_invariant_pair.json'));ctx=fmpq_mpoly_ctx.get(('s','q'));s,q=ctx.gens();A=fmpq_mpoly(r['H_invariant'],ctx);R=A.resultant(q*q-s**3,'q');d=int(R.degrees()[0]);co=[0]*(d+1)
for e,c in R.to_dict().items():assert not e[1];co[int(e[0])]=c
F=fmpq_poly(co);c,factors=F.factor();record={'status':'PASS_EXACT_TZERO_DIAGONAL_RECIPROCAL_EXCEPTION_SUPPORT','degree':d,'factors':[{'degree':int(g.degree()),'multiplicity':int(e),'coefficients':list(map(str,g.coeffs()))} for g,e in factors],'seconds':time.monotonic()-st};Path('work/4791_tzero_diagonal_exception_support.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],[(g['degree'],g['multiplicity']) for g in record['factors']],record['seconds'],flush=True)
# Find a small-prime completely split quadratic fiber over the new irreducible degree495 s-factor.
big=next(a for a in json.load(open('work/4788_exact_exception_resultant_factorization.json'))['factors'] if a['degree']==495);from flint import nmod_mpoly_ctx
for prime in [1013,1019,1031,1049,1061,1091,1103,1121,1151,1163,1181,1193,1223,1259]:
 if prime%3!=2:continue
 f=nmod_poly([int(c)%prime for c in big['coefficients']],prime);roots=f.roots()
 for root,mult in roots:
  ss=int(root)
  def specialize(poly):
   out=[0]*27
   for (a,b),c in poly.to_dict().items():out[int(b)]=(out[int(b)]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(ss,int(a),prime))%prime
   return nmod_poly(out,prime)
  B=fmpq_mpoly(r['H_reflected_invariant'],ctx);g=specialize(A).gcd(specialize(B));rr=g.roots()
  if g.degree()==2 and len(rr)==2 and all(e==1 for a,e in rr):
   fibers=[]
   for qq,e in rr:
    qq=int(qq);xx=pow(qq,pow(3,-1,prime-1),prime);yy=ss*pow(xx,-1,prime)%prime;assert xx*yy%prime==ss and xx**3%prime==qq;fibers.append({'q':qq,'x':xx,'y':yy})
   discovery={'status':'GF_SPLIT_FIBER_PROPOSAL_FOR_EXACT_DEGREE495_EXCEPTION','prime':prime,'s':ss,'gcd_coefficients':list(map(int,g.coeffs())),'fibers':fibers};Path('work/4791_degree495_split_fiber_proposal.json').write_text(json.dumps(discovery,indent=2)+'\n');print(discovery,flush=True);raise SystemExit
print('NO_SPLIT_PROPOSAL_IN_TESTED_PRIMES',flush=True)
