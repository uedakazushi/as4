"""Exact checks for symmetric Clifford relation planes and their right twists."""
from itertools import combinations, combinations_with_replacement
import sympy as sp


def symmetric_basis(n):
    result = []
    for i, j in combinations_with_replacement(range(n), 2):
        matrix = sp.zeros(n)
        matrix[i,j] = matrix[j,i] = 1
        result.append(matrix)
    return result


def alternating_entries(m):
    return sp.Matrix([m[i,j]-m[j,i] for i,j in combinations(range(m.rows),2)])


def verify_cubic_identities():
    coordinates = sp.symbols("v:4")
    unknowns = sp.symbols("h:16")
    endomorphism = sp.Matrix(4,4,unknowns)
    output = endomorphism*sp.Matrix(coordinates)
    minors = {(i,j):coordinates[i]*output[j]-coordinates[j]*output[i]
              for i,j in combinations(range(4),2)}
    for i,j,k in combinations(range(4),3):
        identity = coordinates[i]*minors[j,k]-coordinates[j]*minors[i,k]+coordinates[k]*minors[i,j]
        assert sp.expand(identity) == 0
    coefficients = [c for minor in minors.values() for c in sp.Poly(minor,*coordinates).coeffs()]
    kernel = sp.Matrix(coefficients).jacobian(unknowns).nullspace()
    assert len(kernel) == 1 and kernel[0].reshape(4,4) == sp.eye(4)
    print("Four cubic identities and the scalar kernel of the six quadratic minors checked")


def recovery_kernel(plane):
    variables = sp.Matrix(4,4,sp.symbols("x:16"))
    equations = sp.Matrix.vstack(*[alternating_entries(b*variables.T) for b in plane])
    kernel = equations.jacobian(list(variables)).nullspace()
    return [v.reshape(4,4) for v in kernel]


def verify_twisted_example():
    # The four dual squares form a regular sequence; the six cross terms span R.
    relation = [m for m in symmetric_basis(4) if m.trace() == 0]
    g = sp.Matrix([[0,0,0,2],[3,0,0,0],[0,5,0,0],[0,0,7,0]])
    p = sp.Matrix([[1,1,0,0],[0,1,2,0],[0,0,1,3],[0,0,0,1]])
    basis = [p*m*g.inv().T*p.T for m in relation]
    kernel = recovery_kernel(basis)
    assert len(kernel) == 1
    relative = kernel[0]*(p*g*p.inv()).inv()
    scalar = relative[0,0]
    assert scalar and relative == scalar*sp.eye(4)
    assert [b*kernel[0].T/scalar for b in basis] == [p*m*p.T for m in relation]
    print("The 36×16 relation equations recover the conjugated four-cycle and its Clifford base")


def fixed_four_spaces(blocks):
    slots = [i for i,n in enumerate(blocks) for _ in range(n)]
    choices = {tuple(selected.count(i) for i in range(len(blocks)))
               for selected in combinations(slots,4)}
    dimensions = {m:sum(k*(n-k) for k,n in zip(m,blocks)) for m in choices}
    maximum = max(dimensions.values())
    return maximum, sorted(m for m in choices if dimensions[m] == maximum)


def verify_nonidentity_twist_bounds():
    for blocks, bound in [((6,3,1),11), ((3,4,3),8)]:
        assert fixed_four_spaces(blocks)[0] == bound
    assert fixed_four_spaces((7,3)) == (14,[(3,1)])
    assert fixed_four_spaces((6,4)) == (12,[(2,2),(3,1)])
    for cap, bound in ((4,8),(3,6)):
        maxima = []
        for length in range(1,11):
            for blocks in combinations_with_replacement(range(1,cap+1),length):
                if sum(blocks) == 10:
                    maxima.append(fixed_four_spaces(blocks)[0])
        assert max(maxima) == bound
    print("Fixed four-space bounds and the three twenty-dimensional involution types checked")


if __name__ == "__main__":
    verify_cubic_identities()
    verify_twisted_example()
    verify_nonidentity_twist_bounds()
    print("PASS: Clifford symmetrizers and twist recovery")
