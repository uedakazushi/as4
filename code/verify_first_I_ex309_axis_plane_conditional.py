"""Positive gates of the three-linear exhaustion at (x,y,t)=(2,0,3)."""
from functools import cache
from itertools import combinations, combinations_with_replacement

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import archive

SLUG = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'
P = 1009
X, Y, T = 2, 0, 3


def check():
    family = archive(SLUG+'generic_three_parameter_AS_family.json')
    quadrics = archive(SLUG+'fifteen_necessary_quadrics.json')
    witness = archive(SLUG+'three_linear_generic_exhaustion.json')
    literal = archive(witness['literal_data'])
    old = fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    ctx = nmod_mpoly_ctx.get(tuple('u'+str(i) for i in range(9)),P)
    u, zero = ctx.gens(), ctx.constant(0)

    @cache
    def terms(text):
        out = {}
        for ex,c in fmpq_mpoly(text,old).to_dict().items():
            value = int(c.numerator)*pow(int(c.denominator),-1,P)
            for base, power in zip((X,Y,T),ex[12:]):
                value = value*pow(base,int(power),P)%P
            at = ex[:12]
            out[at] = (out.get(at,0)+value)%P
        return out

    def scalar(text):
        coeff = terms(text)
        assert all(not any(m) for m in coeff)
        return sum(coeff.values())%P

    L = [[scalar(z) for z in row] for row in family['linear_rows']]
    G = [[0]*3 for _ in range(12)]
    inv2 = pow(2,-1,P)
    G[0][0],G[2][0],G[7][0] = -inv2,X*inv2,pow(4,-1,P)
    G[2][1],G[10][2] = 3*inv2,1
    assert all(sum(L[i][k]*G[k][j] for k in range(12))%P == int(i==j) for i in range(3) for j in range(3))
    free = witness['free_indices']
    basis = [[(int(i==j)-sum(G[i][k]*L[k][j] for k in range(3)))%P for j in free] for i in range(12)]
    images = [sum((c*x for c,x in zip(row,u)),zero) for row in basis]
    assert images[0]+2*images[7] == u[0] and all(images[j]==u[i] for i,j in enumerate(free) if i)
    assert all(not sum((c*z for c,z in zip(row,images)),zero) for row in L)

    def evaluate(text):
        poly = zero
        for mon, scalar_value in terms(text).items():
            term = ctx.constant(scalar_value)
            for v, degree in zip(images,mon):
                if degree:
                    term *= v**degree
            poly += term
        return poly

    kernel = {}
    for index,row in zip(combinations(range(12),2),family['global_kernel_numerator']):
        kernel[index] = sum((scalar(s)*v for s,v in zip(row,images)),zero)

    @cache
    def pf(indices):
        if not indices:
            return ctx.constant(1)
        return sum(((-1)**(j+1)*kernel[indices[0],indices[j]]*pf(indices[1:j]+indices[j+1:])
                    for j in range(1,len(indices))),zero)

    Q = [evaluate(text) for text in quadrics['known_six_quadrics']+[r['quadric'] for r in quadrics['records']]+[quadrics['reflected_quadric']]]
    indices = list(combinations(range(12),8))
    pfaffians = [pf(indices[j]) for j in witness['compact_Pf_indices']]
    ranks = []
    for n in (9,8):
        mons = [tuple(word.count(i) for i in range(9)) for word in combinations_with_replacement(range(n),4)]
        polys = [q*u[i]*u[j] for q in Q for i in range(n) for j in range(i,n)]+pfaffians
        data = [p.to_dict() for p in polys]
        ranks.append(nmod_mat([[int(f.get(m,0)) for f in data] for m in mons],P).rank())
    assert ranks == [471,330]

    def ratios(records):
        values = []
        for n,d in records:
            denominator = scalar(d)
            assert denominator
            values.append(scalar(n)*pow(denominator,-1,P)%P)
        return values

    sextic = nmod_poly(ratios(literal['sextic_coefficients'])+[1],P)
    def six_blocks(key):
        coeff = ratios(literal[key]); assert len(coeff) == 48
        return [nmod_poly(coeff[i:i+6],P) for i in range(0,48,6)]
    a = six_blocks('coordinate_coefficients')
    tangent = six_blocks('tangent_coefficients')
    one, none = nmod_poly([1],P),nmod_poly([],P)
    kernel_a = {}
    for key, poly in kernel.items():
        kernel_a[key] = sum((int(poly.to_dict().get(tuple(int(i==j) for j in range(9)),0))*b
                             for i,b in enumerate(a+[one])),none)%sextic
    norm = nmod_mat(24,24,P)
    pivot = witness['rank_four_pivot']
    for i,j in combinations(range(4),2):
        entry = kernel_a[pivot[i],pivot[j]]
        for k in range(6):
            value = entry*nmod_poly([0]*k+[1],P)%sextic
            for b in range(6):
                norm[6*i+b,6*j+k] = value[b]
                norm[6*j+b,6*i+k] = -value[b]
    image = []
    for mon in witness['image_basis_exponents']:
        v, w = one,none
        for i,degree in enumerate(mon):
            for _ in range(degree):
                v,w = v*a[i]%sextic,(w*a[i]+v*tangent[i])%sextic
        image.append([int(f[i]) for f in (v,w) for i in range(6)])
    assert int(norm.det()) == 168 and int(nmod_mat(image,P).det()) == 861
    print('PASS y=0 generic: conditional quartic ranks 471,330, dual-number norm 168, image determinant 861 (mod 1009)')


if __name__ == '__main__':
    check()
