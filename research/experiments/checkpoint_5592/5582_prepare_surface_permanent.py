from pathlib import Path
s=Path('work/5574_K_surface_exact_fibers.py').read_text();body=s[s.index('class NFPoly:'):s.index('out=[];survivors=')];body=body.replace('class NFPoly:','class NumberFieldPolynomial:').replace('fmpq_mpoly(s,ctx)','fmpq_mpoly(s,self.context)').replace('def __init__(self,q):self.q=q;self.cache={}',"def __init__(self,q):\n  assert q.degree()>0 and q.leading_coefficient()==1\n  self.q=q;self.cache={};self.context=fmpq_mpoly_ctx.get(('u','k'))")
Path('code/exact_number_field_polynomial.py').write_text('''"""Exact polynomials in u over QQ[k]/(q), for caller-certified irreducible q.

All inverses use extended Euclid and are checked by exact multiplication.
Euclidean polynomial gcd, radical, saturation and coefficient encodings are
used to enumerate every geometric point of closed finite parameter fibers.
"""
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
z=fmpq_poly([]);o=fmpq_poly([1])
'''+body)
s=Path('work/5579_finite_extension_arithmetic.py').read_text();p=Path('work/5577_K_surface_closed_local_units.py').read_text();product=p[p.index('class Product:'):p.index('def rank(rows):')]
Path('code/finite_extension_product.py').write_text('''"""Complete products over finite extensions for positive unit certificates.

FiniteElement supplies an explicit zero predicate: python-flint 0.9 native
fq_default scalars otherwise have a truth value of True even at zero.
Product norms multiply EVERY caller-enumerated embedding and assert that
the complete product lies in the prime field, before returning its value.
"""
'''+s+'\n'+product)
print('PREPARED_NF_AND_FINITE_EXTENSION_MODULES')
