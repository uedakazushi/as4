"""Native rational-polynomial Pfaffians with only declared coordinate denominators cleared."""
from functools import lru_cache
from itertools import combinations
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
from scalar_quarter_fixed_projection_kernel import PAIRS

def native_pfaffians(kernel,parameters,inverted_parameters=()):
    parameters=tuple(parameters);allowed={parameters.index(p) for p in inverted_parameters}
    assert kernel.rows==66 and kernel.cols>0
    dimension=kernel.cols
    field=s.QQ.frac_field(*parameters)
    coeffs=[[field.from_sympy(co) for co in row] for row in kernel.tolist()]
    denominator=[0]*len(parameters)
    for row in coeffs:
        for co in row:
            assert len(co.denom)==1
            mon=next(iter(co.denom));assert all(not e or j in allowed for j,e in enumerate(mon))
            denominator=[max(a,b) for a,b in zip(denominator,mon)]
    context=fmpq_mpoly_ctx.get(tuple(['v'+str(j) for j in range(dimension)]+list(map(str,parameters))),ordering='lex')
    C=[[context.constant(0) for j in range(12)] for k in range(12)]
    for row,(j,k) in enumerate(PAIRS):
        terms={}
        for n,co in enumerate(coeffs[row]):
            dm,dc=next(iter(co.denom.items()))
            for pm,nc in co.numer.items():
                mon=tuple(int(l==n) for l in range(dimension))+tuple(e+a-b for e,a,b in zip(pm,denominator,dm))
                value=nc/dc;qq=fmpq(int(value.numerator),int(value.denominator));terms[mon]=terms.get(mon,fmpq(0))+qq
        C[j][k]=context.from_dict(terms);C[k][j]=-C[j][k]
    @lru_cache(None)
    def pf(indices):
        if not indices:return context.constant(1)
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:]) for j in range(1,len(indices))),context.constant(0))
    sources=[(tuple(ix),pf(tuple(ix))) for ix in combinations(range(12),8)]
    return {'context':context,'C':C,'pfaffian':pf,'SS':pf(tuple(range(6))),'sources':sources,'unit_denominator_exponents':denominator}
