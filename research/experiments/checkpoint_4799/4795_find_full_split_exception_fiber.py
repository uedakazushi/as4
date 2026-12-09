from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
import sympy
st=time.monotonic();r=json.load(open('work/4783_tzero_exception_invariant_pair.json'));ctx=fmpq_mpoly_ctx.get(('s','q'));A=fmpq_mpoly(r['H_invariant'],ctx);B=fmpq_mpoly(r['H_reflected_invariant'],ctx);big=next(a for a in json.load(open('work/4788_exact_exception_resultant_factorization.json'))['factors'] if a['degree']==495);tried=[]
for prime in sympy.primerange(1009,3000):
 prime=int(prime)
 if prime%3!=1:continue
 f=nmod_poly([int(c)%prime for c in big['coefficients']],prime)
 if f.degree()!=495 or f.gcd(f.derivative()).degree():continue
 roots=f.roots();tried.append({'prime':prime,'s_roots':len(roots)})
 for root,mult in roots:
  ss=int(root)
  def specialize(poly):
   out=[0]*27
   for (a,b),c in poly.to_dict().items():out[int(b)]=(out[int(b)]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(ss,int(a),prime))%prime
   return nmod_poly(out,prime)
  g=specialize(A).gcd(specialize(B));rr=g.roots()
  if g.degree()!=2 or len(rr)!=2 or any(e!=1 for a,e in rr):continue
  fibers=[]
  for qq,ee in rr:
   qq=int(qq);xr=nmod_poly([-qq,0,0,1],prime).roots()
   if len(xr)!=3:break
   for xx,ee in xr:
    xx=int(xx);yy=ss*pow(xx,-1,prime)%prime;fibers.append({'q':qq,'x':xx,'y':yy})
  if len(fibers)==6:
   report={'status':'GF_COMPLETE_SIX_POINT_FIBER_FOR_DEGREE495_TZERO_EXCEPTION','prime':prime,'s':ss,'q_gcd_coefficients':list(map(int,g.coeffs())),'fibers':fibers,'tried':tried,'seconds':time.monotonic()-st};Path('work/4795_complete_exception_split_fiber.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True);raise SystemExit
raise RuntimeError('No fullsplit found in bound')
