"""Construct exact necessary plane equations on the normalized q+ parent r=-1."""
from flint import fmpq_mpoly_ctx

import verify_first_I_ex269_rminusone as ex

R = fmpq_mpoly_ctx.get(('v', 'B', 'k'))
v, b, k = R.gens()
zero, one = R.constant(0), R.constant(1)
minimal_polynomial = k*k + 2*k - 1
quadratic_ids = (0, 1, 3, 7, 20)
minor_ids = (
    (0, 1, 3, 7, 12, 14, 15, 17, 25),
    (0, 3, 7, 11, 13, 15, 20, 21, 23),
    (14, 15, 16, 17, 20, 21, 22, 23, 24),
)
monomials = ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (3, 0))


def traced_row(graph):
    A, Q, V, B, _, _ = ex.C.gens()
    for trace in ex.parity(graph):
        p = ex.strip(trace, (A, A-1, A-2, A-4, Q, 1-Q, V, V+1, B, B-1))
        terms = p.to_dict()
        # Substitute q=a/t after dividing by q^2. Both a and t are units.
        low = min(2-j for (_, j, _, _, _, _) in terms)
        columns = {}
        for (i, j, u, b0, e, y), c in terms.items():
            assert not y and e in (0, 1)
            ij = (i+j-2, 2-j-low)
            assert min(ij) >= 0
            column = columns.setdefault(ij, {})
            assert (u, b0, e) not in column
            column[u, b0, e] = c
        yield {m:R.from_dict(d) for m, d in columns.items()}


def source():
    _, Q, V, B, _, Y = ex.C.gens()
    raw = ex.load(ex.H1, 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c')
    src = raw['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    xd = (1-Q)*(1-B)*(1+Q*V)
    xn = (1-Q)*B-2*Q*(1+V)*(1-B)-B*(1+Q*V)*(1-B)
    needed = set(quadratic_ids).union(*minor_ids)
    out = {}
    for owner, row in enumerate(src['actual_h_one_all15_original_quadratics']):
        if owner and all(2*(owner-1)+bit not in needed for bit in (0, 1)):
            continue
        num, den = ex.ZERO, ex.ONE
        for (xx, yy, bb), coeff in row:
            assert not coeff['imag'] and yy <= 1
            n, d = ex.parent(coeff['real'])
            n1, d1 = ex.parent(coeff['den'])
            nn, dd = ex.fraction(ex.checked(n*d1*xn**xx*(2*B)**bb*Y**yy),
                                 ex.checked(n1*d*xd**xx*(1-Q)**bb))
            common = den.gcd(dd)
            num = ex.checked(num*ex.exact(dd, common)+nn*ex.exact(den, common))
            den = ex.checked(den*ex.exact(dd, common))
        assert den and ex.strip(den, ex.RAW_UNITS).is_constant()
        graph = ex.strip(num, ex.RAW_UNITS)
        y0, y1 = (ex.coefficient(graph, 5, i) for i in (0, 1))
        if not owner:
            ref0, ref1 = y0, y1
            assert ref1 == 8*(B-1)**2*Q**2*(1+Q*V)**2
        else:
            actual = ex.strip(y0*ref1-y1*ref0, ex.RAW_UNITS)
            traces = list(traced_row(actual))
            assert len(traces) == 2
            out.update((2*(owner-1)+i, h) for i, h in enumerate(traces))
    assert needed <= out.keys()
    return out



bounds = ((18, 28), (19, 29), (19, 30), (22, 34), (21, 31))
powers = ((1, 14, 8, 8, 1), (1, 15, 8, 7, 1), (1, 16, 8, 8, 1),
          (0, 15, 8, 6, 1), (0, 15, 8, 6, 2))
qs = ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0))


def determinant_bound(matrix, axis):
    sums = {0:0}
    for row in matrix:
        nxt = {}
        for mask, weight in sums.items():
            for j, value in enumerate(row):
                if value and not mask & (1 << j):
                    index = mask | (1 << j)
                    deg = weight+int(value.degrees()[axis])
                    nxt[index] = max(nxt.get(index, 0), deg)
        sums = nxt
    return sums


def formal_bounds(mats):
    axes = []
    for axis in (0, 1):
        current = [determinant_bound(m, axis)[511] for m in mats[:3]]
        cross = determinant_bound(mats[3], axis)
        u = [cross[63^(1 << j)] for j in range(6)]
        current.extend((max(u[0]+u[2], 2*u[1]), max(u[2]+u[5], 2*u[4])))
        axes.append(current)
    return list(zip(*axes))


def mul(x, y):
    a, b = x
    c, d = y
    bd = b*d
    return (a*c+bd, a*d+b*c-2*bd)


def sub(x, y):
    return x[0]-y[0], x[1]-y[1]


def determinant(matrix):
    # Integral Bareiss elimination in Z[k]. The preceding pivot divides
    # the cross-product exactly, so both coordinates divide by its norm.
    mat = [list(row) for row in matrix]
    n = len(mat)
    d0, d1, norm, sign = 1, 0, 1, 1
    for h in range(n-1):
        i = next((i for i in range(h,n) if mat[i][h] != (0,0)), None)
        if i is None:
            return 0, 0
        if i != h:
            mat[h], mat[i] = mat[i], mat[h]
            sign = -sign
        pivot = mat[h][h]
        for i in range(h+1,n):
            lead = mat[i][h]
            for j in range(h+1,n):
                z = sub(mul(pivot,mat[i][j]), mul(lead,mat[h][j]))
                c0, c1 = mul(z,(d0,d1))
                x0, r0 = divmod(c0,norm)
                x1, r1 = divmod(c1,norm)
                assert not r0 and not r1
                mat[i][j] = x0,x1
        a, b = pivot
        d0, d1, norm = a-2*b, -b, a*a-2*a*b-b*b
        assert norm
    a, b = mat[-1][-1]
    return sign*a, sign*b


def raw_values(mats):
    out = [determinant(matrix) for matrix in mats[:3]]
    u = [determinant([[row[i] for i in range(6) if i!=j] for row in mats[3]])
         for j in range(6)]
    u = [(-a,-b) if j%2 else (a,b) for j,(a,b) in enumerate(u)]
    out.extend((sub(mul(u[0], u[2]), mul(u[1], u[1])),
                sub(mul(u[2], u[5]), mul(u[4], u[4]))))
    return out


def check_direction(values, degree):
    for _ in range(degree+1):
        values = [sub(x,y) for x,y in zip(values[1:],values)]
    assert all(x==(0,0) for x in values)


def grids():
    from collections import defaultdict
    from math import prod
    rows = source()
    mats = []
    for ids in minor_ids:
        assert set().union(*(set(rows[i]) for i in ids)) == set(monomials)
        mats.append([[rows[i].get(m, zero) for m in monomials] for i in ids])
    assert all(set(rows[i])==set(qs) for i in quadratic_ids)
    mats.append([[rows[i][m] for m in qs] for i in quadratic_ids])
    raw_bounds = formal_bounds(mats)
    assert raw_bounds == [(34,45), (35,46), (36,47), (37,49), (36,47)]
    # Each numerator and gate times the proposed bounded interpolant agree
    # on a grid exceeding both formal degrees in each variable.
    nv = max(max(x,p[0]+p[1]+dv) for (x,y),p,(dv,db) in zip(raw_bounds,powers,bounds))+1
    nb = max(max(y,sum(p[2:])+db) for (x,y),p,(dv,db) in zip(raw_bounds,powers,bounds))+1
    assert (nv,nb)==(38,50) and nv*nb*len(bounds)*2<100000
    # Convert each distinct entry to two short integer coefficient lists.
    poly_entries = []
    indices = {}
    templates = []
    for matrix in mats:
        template = []
        for row in matrix:
            sel = []
            for f in row:
                key = str(f)
                if key not in indices:
                    indices[key] = len(poly_entries)
                    co = []
                    for (i,j,e),c in f.to_dict().items():
                        assert c.q==1 and e<=1 and 3*i+2*j<=100
                        co.append((int(i),int(j),int(e),int(c.p)))
                    poly_entries.append(co)
                sel.append(indices[key])
            template.append(sel)
        templates.append(template)
    out = [[] for _ in bounds]
    for v0 in range(3,3+nv):
        # First specialize v. Only scalar pairs are used from this point.
        fixed = []
        for entry in poly_entries:
            cols = defaultdict(lambda:[0,0])
            for i,j,e,c in entry:
                cols[j][e] += c*v0**i
            fixed.append(list(cols.items()))
        lines = [[] for _ in bounds]
        for b0 in range(3,3+nb):
            bv = [b0**j for j in range(1+max(j for c in fixed for j,_ in c))]
            values = [(sum(x*bv[j] for j,(x,_) in c), sum(y*bv[j] for j,(_,y) in c)) for c in fixed]
            mats_at = [[[values[i] for i in row] for row in t] for t in templates]
            for i,(c0,c1) in enumerate(raw_values(mats_at)):
                den = prod(g**e for g,e in zip((v0,v0+1,b0,b0-1,b0-2),powers[i]))
                z0, r0 = divmod(c0, den)
                z1, r1 = divmod(c1, den)
                assert not r0 and not r1
                assert max(abs(z0).bit_length(),abs(z1).bit_length())<40000
                lines[i].append((z0,z1))
        for i,line in enumerate(lines):
            check_direction(line,bounds[i][1])
            out[i].append(line)
    for i,table in enumerate(out):
        for col in zip(*table):
            check_direction(col,bounds[i][0])
    return [[row[:db+1] for row in table[:dv+1]] for table,(dv,db) in zip(out,bounds)]


if __name__ == '__main__':
    import resource
    import signal
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    result = grids()
    print('PASS exact r=-1 source, three determinants and two Veronese equations',
          [(len(t)-1,len(t[0])-1) for t in result])
