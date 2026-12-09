"""Exclude three rank-one stars by exact minors and cover the remaining AS locus."""
from itertools import permutations

from flint import fmpq_mpoly

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, singular
from verify_scalar_minus_zero_simple_one_binary import W, Z
from verify_scalar_minus_zero_simple_twelve_rank_one_centroid import equations


ROW_SETS = ((11,9,0,16,2,15,10,17,14,6), (14,12,7,17,6,0,8,3,9,15), (8,3,6,5,15,16,12,0,1,13))


def determinant(matrix):
    # Bareiss elimination in QQ[z,w]. The chosen minors are nonzero.
    n = len(matrix)
    previous = RING.constant(1)
    sign = 1
    for j in range(n-1):
        pivot_row = next(i for i in range(j,n) if matrix[i][j])
        if pivot_row != j:
            matrix[pivot_row],matrix[j] = matrix[j],matrix[pivot_row]
            sign = -sign
        pivot = matrix[j][j]
        for i in range(j+1,n):
            for col in range(j+1,n):
                matrix[i][col] = (matrix[i][col]*pivot-matrix[i][j]*matrix[j][col])/previous
        previous = pivot
    return sign*matrix[-1][-1]


def remove_units(f,units):
    assert f
    while not (divisor := f.gcd(units)).is_constant():
        f = f/divisor
    return f/f.leading_coefficient()


def check():
    even, _, _, _ = equations(Z,W,parameters=(Z,W),rank_one_neighbours=(0,1))
    columns = {}
    rows = []
    for equation in even:
        coefficients = {}
        for powers,v in equation.terms():
            if powers[2:] == (0,0,0,2):
                continue
            col = columns.setdefault(powers[2:],len(columns))
            coefficients.setdefault(col,{})[powers[:2]] = v
        rows.append({j:RING.from_dict(v) for j,v in coefficients.items()})
    assert (len(rows),len(columns)) == (18,10)
    zero, one = RING.constant(0), RING.constant(1)
    z,w = RING.gens()
    spectrum = fmpq_mpoly(str(OPEN_POLY), RING)
    noncentroid = spectrum*(3-z-w)*(1+z+w)*(3*z-w-1)*(3*w-z-1)
    conditions = []
    for indices in ROW_SETS:
        matrix = [[rows[i].get(j,zero) for j in range(10)] for i in indices]
        f = remove_units(determinant(matrix),spectrum)
        degree = max(i+j for (i,j),_ in f.terms())
        for a,b,c in permutations((zero,one,z)):
            g = sum(v*(c-a)**i*(w-a)**j*(b-a)**(degree-i-j) for (i,j),v in f.terms())
            g = remove_units(g,noncentroid)
            if g not in conditions:
                conditions.append(g)
    assert len(conditions)==18
    src = ('LIB "elim.lib";ring R=0,(z,w),dp;ideal I='+','.join(map(str,conditions))+
           ';ideal G=std(sat(I,ideal('+str(noncentroid)+'))[1]);print("RESULT");print(reduce(1,G));')
    assert singular(src)=='0'
    print('PASS: there are no three rank-one stars. Any remaining regular twelve-arrow point has an independent-row dense rank-two star.')


if __name__=='__main__':
    check()
