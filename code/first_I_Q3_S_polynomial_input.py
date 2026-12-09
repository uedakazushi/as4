"""Deterministic polynomial row/column unit scaling of the cubic S matrix."""
import math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_parameter_fraction import PC

def build(inp):
    ctx=fmpq_mpoly_ctx.get(('k','tau'));factors=[fmpq_mpoly(s,ctx)for s in inp['fixed_factor_polynomials']];nc=len(inp['columns']);raw=[[c['cubic_coefficients'][i]for c in inp['columns']]for i in range(22)];cores=[[fmpq_mpoly(r['factor_free_rational_coefficient_core'],ctx)for r in row]for row in raw];v=[[r['signed_fixed_factor_valuations']for r in row]for row in raw];rs=[[min(v[i][j][h]for j in range(nc)if cores[i][j])for h in range(19)]for i in range(22)];cs=[[min((v[i][j][h]-rs[i][h]for i in range(22)if cores[i][j]),default=0)for h in range(19)]for j in range(nc)];M=[];constants=[]
    for i in range(22):
        row=[]
        for j in range(nc):
            p=cores[i][j]
            if p:
                for h,f in enumerate(factors):e=v[i][j][h]-rs[i][h]-cs[j][h];assert 0<=e<=128;p*=f**e
            row.append(p)
        D=math.lcm(*(int(c.denominator)for p in row for c in p.to_dict().values()));constants.append(D);M.append([PC.from_dict({e:int(c*D)for e,c in p.to_dict().items()})for p in row])
    return M,{'row_factor_shifts':rs,'column_factor_shifts':cs,'row_integer_scales':constants}
