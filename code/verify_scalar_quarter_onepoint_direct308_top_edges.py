"""Determine all three nonzero top edges on the three-mixed Fermat graph."""
from itertools import combinations

from verify_scalar_quarter_onepoint_direct307_fermat_phase_linear import signed_rows


def det(columns, matrix, one, zero):
    """Expand by row with one entry per subset of the selected columns."""
    partial = {0: one}
    for row in matrix:
        next_row = {}
        for mask,co in partial.items():
            for j,index in enumerate(columns):
                bit = 1 << j
                if mask & bit or not row[index]:
                    continue
                key = mask | bit
                signed = (-1)**((mask >> (j+1)).bit_count())
                next_row[key] = next_row.get(key,zero) + signed*co*row[index]
        partial = next_row
    return partial.get((1<<len(columns))-1,zero)


def check():
    ctx,S = signed_rows()
    one,zero = ctx.constant(1),ctx.constant(0)
    # v0 is already normalized to 1 in every entry of S, so this ring variable
    # is free for the ratio of its second signed row to its nonzero first row.
    rho,t,*tail = ctx.gens()
    x,y,z = tail[-3:]
    powers = (5,4,4,5,5,4)
    F,G = [[f // y**e for f,e in zip(row,powers)] for row in S]
    assert all(f*y**e==v for row,source in zip((F,G),S)
               for f,e,v in zip(row,powers,source))
    U = x+z*t
    D0 = y*t-t*t+1
    D1 = U*U-y*z*U-y*y
    target = x*z*(t*t+1)+(x*x+z*z-y*y)*t
    assert target == t*D1+z*U*D0 and target==U*(x*t+z)-y*y*t
    assert F[0]-2*G[0]==y*D0 and F[1]-2*G[1]==D1
    last = [F[i]+2*G[i] for i in (3,4,5)]
    assert last[1]-t*last[0]==-U*D0
    assert last[2]+U*last[0]==-t*D1

    phases = ctx.gens()[2:9]
    matrix = []
    for f,g in zip(F,G):
        equation = g-rho*f
        coefficients = [equation.derivative(i) for i in range(2,9)]
        free = equation - sum((a*b for a,b in zip(coefficients,phases)),zero)
        assert all(max(h.degrees()[2:9]) <= 0 for h in coefficients+[free])
        matrix.append(coefficients+[free])
    assert all(not det(cols,matrix,one,zero) for cols in combinations(range(7),6))
    common = (2*rho+1)*(2*rho-1)**2*target/512
    first = det((0,1,2,4,5,7),matrix,one,zero)
    second = det((2,3,4,5,6,7),matrix,one,zero)
    assert first == common*z*t**3*y**4*D1
    assert second == common*y**6*U*D0
    assert (x*x+z*z-y*y)**2-4*x*x*z*z == ((x-z)**2-y*y)*((x+z)**2-y*y)
    print("PASS. The top edge ratio satisfies xz(t²+1)+(x²+z²−y²)t=0 at every nonzero graph parameter.")


if __name__ == "__main__":
    check()
