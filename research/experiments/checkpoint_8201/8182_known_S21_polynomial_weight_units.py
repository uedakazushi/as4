"""Positive unit recognition for polynomial weights, by exact declared-factor division."""
from functools import lru_cache
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
ctx=fmpq_mpoly_ctx.get(('k','tau'))
factor_strings=['k','tau','tau-2','tau-4','k^2-k*tau+2*k+1','k-1','k+1','(k+5)*tau-6*k+6','(5*k+1)*tau+6*k-6','k-2','2*k-1','k-8','8*k-1','k-3','3*k-1','k-5','5*k-1','k+2','2*k+1','k+5','5*k+1']
factors=[fmpq_mpoly(s,ctx)for s in factor_strings]
@lru_cache(maxsize=2048)
def _decompose(token):
    original=ctx.from_dict({(a,b):fmpq(q)for a,b,q in token})
    if not original:return None
    assert len(original)<=64 and max(sum(e)for e in original.to_dict())<=16
    remainder=original;powers=[]
    for factor in factors:
        exponent=0
        while remainder:
            quotient,residual=divmod(remainder,factor)
            if residual:break
            remainder=quotient;exponent+=1
        powers.append(exponent)
    data=remainder.to_dict()
    if set(data)!={(0,0)}:return None
    scalar=data[(0,0)];reconstructed=ctx.constant(scalar)
    for factor,exponent in zip(factors,powers):reconstructed*=factor**exponent
    assert reconstructed==original
    return str(scalar),tuple(powers)
def decompose(terms):
    token=tuple(sorted((int(a),int(b),str(q))for(a,b),q in terms.items()if q))
    result=_decompose(token)
    return None if result is None else dict(q=result[0],powers=list(result[1]))
