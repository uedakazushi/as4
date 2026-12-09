"""Real symmetric and alternating frames for ordinary transverse parents on the B2s difference chart."""
from functools import cache, reduce
from itertools import combinations
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx
import sympy as sym

from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_two_point_b2s_word_model import A as source_a,B as source_b,quadrics
from scalar_quarter_u111_positive_phase_graph import primitive


base = fmpq_mpoly_ctx.get(('A','B'))
X,Y = base.gens()
zero,one = base.constant(0),base.constant(1)
R = fmpq_mpoly_ctx.get(('A','B','a','h','b','d','e','k','j'))
A,B,a,h,b,d,e,k,j = R.gens()
Z,O = R.constant(0),R.constant(1)
gates = (e,k-1,k+1,j-1,j+1)
free = (0,1,3,4,5,9)


@cache
def matrix():
    data = reconstruct_unit_kernel(quadrics('difference'),(source_a,source_b),())
    assert data['uniform_constraint_rank']==54
    C = [[[zero]*12 for _ in range(12)] for _ in range(12)]
    for (i,j),r in zip(combinations(range(12),2),data['kernel'].tolist()):
        C[i][j] = [fmpq_mpoly(str(sym.expand(p)).replace('**','^'),base) for p in r]
        C[j][i] = [-f for f in C[i][j]]
    return C


def word(i,j):
    def S(a,b):
        return one*(int((i,j)==(a,b))+int((i,j)==(b,a)))/2
    return [S(0,0),S(0,2)+S(0,3),S(1,1)-S(1,2)-S(1,3),S(1,2)-S(1,3),
            S(1,2)+S(1,3)-S(0,2)+S(0,3),-4*S(2,3)+X*S(0,1)+Y*(S(0,2)-S(0,3))]+[
                one*(int((i,j)==(a,b))-int((i,j)==(b,a))) for a,b in combinations(range(4),2)]


@cache
def incidence(pole):
    units = gates if pole else gates+(a-b,)
    second = -1+e*b+e if pole else -a+e*b+e+1
    fixed = {2:second,6:-B*(e if pole else e+1)+second+2*h-2*e*d,
             7:-h,8:-O if pole else -a,10:e*b,11:-e}
    vertices = ((2,(Z,O,h) if pole else (O,a,h),k),(3,(O,b,d),j))
    rows = {}
    for mark,coords,ratio in vertices:
        col = [(ratio if n<6 else O)*sum((f.compose(A,B)*t for f,t in zip(r,coords)),Z)
               for n,r in enumerate(zip(*(word(mark,l) for l in (0,1,5-mark))))]
        for row in matrix():
            r = [sum((f.compose(A,B)*t for f,t in zip(v,col)),Z) for v in zip(*row)]
            rows[len(rows)] = primitive([r[i]+(r[2] if i==1 else Z) for i in free]+[
                sum((r[i]*f for i,f in fixed.items()),Z)],units)
    targets = ((8,5),(0,3),(1,2),(2,1),(6,4),(12,0)) if pole else (
        (21,5),(0,0),(1,3),(6,4),(15,2),(2,1))
    pivots = []
    for n,l in targets:
        row = rows.pop(n)
        assert row[l] and primitive([row[l]],units)[0].is_constant()
        pivots.append((l,row))
        for label,r in rows.items():
            if r[l]:
                rows[label] = primitive([row[l]*p-r[l]*q for p,q in zip(r,row)],units)
    assert all(not any(r[:-1]) for r in rows.values())
    return fixed,pivots,{n:r[-1] for n,r in rows.items() if r[-1]}


def sub(f,l,num,den):
    if not f:
        return f
    result = {}
    for m,t in f.to_dict().items():
        power = m[l]
        result.setdefault(power,{})[m[:l]+(0,)+m[l+1:]] = t
    degree = max(result)
    return sum((R.from_dict(row)*num**i*den**(degree-i) for i,row in result.items()),Z)


def solve_row(rows,n,l,units):
    f = rows[n]
    den = f.derivative(l)
    assert den and not den.derivative(l) and primitive([den],units)[0].is_constant()
    num = den*R.gens()[l]-f
    new = {key:primitive([sub(g,l,num,den)],units)[0] for key,g in rows.items() if key!=n}
    return new,(l,num,den)


def evalrow(row,points):
    z = points[0][0]*0
    degrees = [max([0]+[f.degrees()[l] for f in row if f]) for l in range(9)]
    def evaluate(f):
        return sum((t*prod(num**i*den**(d-i) for (num,den),i,d in zip(points,m,degrees))
                    for m,t in f.to_dict().items()),z)
    vals = [evaluate(f) for f in row]
    common = reduce(lambda p,q:p.gcd(q),(f for f in vals if f),z)
    return [f/common for f in vals] if common else vals


def graph(fixed,pivots,points):
    z,o = points[0][0]*0,points[0][0]*0+1
    vals = {6:o}
    for l,row in reversed(pivots):
        r = evalrow(row,points)
        num = -sum((r[i]*f for i,f in vals.items()),z)
        den = r[l]
        gc = num.gcd(den)
        vals = {i:f*(den/gc) for i,f in vals.items()}
        vals[l] = num/gc
    fractions = {i:evalrow([f,O],points) for i,f in fixed.items()}
    scale = reduce(lambda p,q:p*(q/p.gcd(q)),(t[1] for t in fractions.values()),o)
    phase = {free[i]:v*scale for i,v in vals.items() if i!=6}
    phase.update({i:n*(scale/d)*vals[6] for i,(n,d) in fractions.items()})
    phase[2] += phase[1]
    def lift(f):
        return sum((c*points[0][0]**i*points[1][0]**j*points[0][1]**(2-i)*points[1][1]**(2-j)
                    for (i,j),c in f.to_dict().items()),z)
    m = [[sum((lift(f)*phase[l] for l,f in enumerate(col)),z) for col in row] for row in matrix()]
    common = reduce(lambda p,q:p.gcd(q),(f for row in m for f in row if f),z)
    return [[f/common for f in row] for row in m]
