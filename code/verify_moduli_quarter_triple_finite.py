"""Full cubic tangent at the finite-projective quarter-root triple spectra.

Reconstruct each 2|2 flattening from its original cyclic coefficients.  The
source AS theorem fixes rank(mu)=44 in characteristic zero, so equality
modulo 97 lifts both syzygy charts and the nonzero tangent rank minors.
"""
from itertools import product

from sympy import GF, Matrix, diag

from verify_moduli_nil22_retwists import theta_ranks


PRIME = 97
FIELD = GF(PRIME)
SWAP = Matrix([[0, 1], [1, 0]])


def relations(root, chart, h, slope=0):
    words = {}

    def orbit(word, value):
        for _ in range(4):
            value = int(value) % PRIME
            assert words.setdefault(word, value) == value
            value *= root if word[-1] == 3 else -root
            word = word[-1:] + word[:-1]

    if chart in ('filtered', 'cubic'):
        operator = diag(h, -root*pow(h, -1, PRIME))
        pure = SWAP*operator.T
        alternating_slots = SWAP
    else:
        pure = diag(1, -root)
        operator = diag(h,h) if chart == 'scalar' else Matrix([[0,1],[-root,0]])
        alternating_slots = operator.inv_mod(PRIME)*pure.T
    for j,k in product(range(2),repeat=2):
        orbit((j,k,3,3), -pure[j,k])
        orbit((j,3,k,3), alternating_slots[j,k])

    if chart == 'filtered':
        second_operator = diag(1,-1)*operator
        skew = second_operator.inv_mod(PRIME)*pure.T
        for j,k in product(range(2),repeat=2):
            orbit((j,k,2,2), pure[j,k])
            orbit((j,2,k,2), skew[j,k])
        orbit((1,1,1,2) if h == 1 else (0,0,0,2), 1)
        orbit((0,0,0,1) if h == 1 else (0,1,1,1), 1)
    else:
        orbit((0,2,2,2), 1)
        if chart == 'cubic':
            cubic = (0,0,0,-1,0,-root,1,0)
            orbit((0,0,0,1), 1)
        else:
            orbit((1,2,2,2), slope)
            cubic = (slope,root,-root,-root*slope,root,root*slope,-root*slope,1)
        for word, coefficient in zip(product(range(2),repeat=3),cubic):
            orbit(word+(2,),coefficient)

    flattening = Matrix(16,16,lambda a,b: words.get((a//4,a%4,b//4,b%4),0))
    flattening = flattening.to_DM().convert_to(FIELD)
    pivots = flattening.rref()[1]
    assert len(pivots) == 6
    return flattening.extract(range(16),pivots)


def main():
    for root in (22,75):
        assert root**2 % PRIME == PRIME-1
        square_roots = [h for h in range(PRIME) if (h*h+root) % PRIME == 0]
        assert len(square_roots) == 2
        cases = [('filtered',1),('filtered',root),('cubic',1),('cubic',-1)]
        cases.extend(('scalar',h) for h in square_roots)
        for chart,h in cases:
            assert theta_ranks(relations(root,chart,h)) == (44,45)
        for slope in (0,2,*square_roots):
            assert (1+root*slope**2) % PRIME
            assert theta_ranks(relations(root,'antidiagonal',None,slope)) == (44,44)
        print(f'root {root} mod 97: six orbit tangents 15, curve tangents 16')
    print('PASS twelve rigid components and two curve components')


if __name__ == '__main__':
    main()
