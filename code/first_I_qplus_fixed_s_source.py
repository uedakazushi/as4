"""Native r=-1 section of the three parent minors, before eliminating n and ell."""
import math

from flint import fmpq
from first_I_qplus_gdim274_square_source import determinant
from verify_first_I_qplus_gdim269_diagonal_empty import (
    CTX, N, R as S, L, SETS, primitive, max_assignment, ONE, ZERO,
)


def specialize_rows(rows):
    denominator = math.lcm(*(int(fmpq(v).denominator)
                              for row in rows for entry in row for _,v in entry['real']))
    def entry(source):
        assert not source['imag'] and source['den'] == [[[0,0,0,0,0],'1']]
        data = [{},{}]
        for (i,s,r,e,k),v in source['real']:
            coefficient = fmpq(v)*denominator*(-1)**r
            assert k<2 and coefficient.denominator==1
            key = i,s,e
            data[k][key] = data[k].get(key,0)+coefficient.numerator
        return tuple(CTX.from_dict(d) for d in data)
    return [[entry(g) for g in row] for row in rows]


def exact_forms(rows, phase):
    matrix = specialize_rows(rows)
    gates = (S,S-1,S+1)
    common = ONE
    for j in range(9):
        for factor in gates:
            while all(not q%factor for row in matrix for q in row[j]):
                for row in matrix:
                    row[j] = tuple(q//factor for q in row[j])
                common *= factor
    n_bounds = [max_assignment([[max(z[0] for z,_ in g['real']) for g in rows[i]]
                                for i in subset]) for subset in SETS]
    assert n_bounds == [16,16,19]
    # For the third minor, two highest rows (8 and 9) are proportional by
    # the identities verified for all nine columns in the original projection.
    total = [[max(m[0]+m[3] for m,_ in g['real']) for g in row] for row in rows]
    assert all(total[i][j] == total[i][0]-total[1][0]+total[1][j]
               for i in SETS[2] for j in range(9))
    assert max_assignment([total[i] for i in SETS[2]]) == 19 and {8,9} <= set(SETS[2])
    samples = [[],[],[]]
    scales = ((7,30,8),(7,30,8),(6,28,8))
    for x in range(max(n_bounds)+1):
        if x%5==0:
            phase(f'original determinant n-slices {x} through {min(x+4,19)}')
        sliced = [[tuple(q.subs({'n':x}) for q in pair) for pair in row] for row in matrix]
        for i,subset in enumerate(SETS):
            if x>n_bounds[i]:
                continue
            factor,rem = divmod(math.prod(g**h for g,h in zip(gates,scales[i],strict=True)),common)
            assert not rem
            factor *= L**2*(L**2-(x-3)*(x+1))**2
            value = []
            for component in determinant([sliced[j] for j in subset]):
                quotient,rem = divmod(component,factor)
                assert not rem and quotient*factor==component
                value.append(quotient)
            samples[i].append(value)
    forms = []
    for values,bound in zip(samples,n_bounds,strict=True):
        pair = []
        for j in (0,1):
            differences = [v[j] for v in values[:bound-3]]
            result,falling = ZERO,ONE
            for order in range(bound-3):
                coefficient,rem = divmod(differences[0],math.factorial(order))
                assert not rem
                result += coefficient*falling
                falling *= N-order
                differences = [b-a for a,b in zip(differences,differences[1:])]
            assert all(result.subs({'n':x})==v[j] for x,v in enumerate(values))
            pair.append(result)
        forms.append(primitive(*pair))
    assert [f[0].degrees() for f in forms] == [(8,15,8),(8,15,8),(11,17,11)]
    return forms
