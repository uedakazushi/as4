"""Transverse Schur equations at a regular-Jordan point of the quantum component."""
from itertools import combinations, combinations_with_replacement

import sympy as sp

from moduli_tangent import build_tangent_data
from verify_moduli_central_binary_component import mu_matrix, vectorize
from verify_moduli_regular_unipotent_cy import pair_bases
from verify_moduli_regular_unipotent_quantum import skew


def quantum_parameters():
    identity = sp.eye(4)
    jordan = sp.Matrix(4,4,lambda i,j:int(i+1 == j))
    powers = [identity,jordan,jordan**2,jordan**3]
    poly = [1,-sp.S.One/4,sp.S.One/32,-sp.S.One/384]
    twist = sum((p*m for p,m in zip(poly,powers)),sp.zeros(4))
    coeff = {(1,2):-sp.S.Half,(1,3):-7*sp.S.Half,(2,3):-3*sp.S.Half}
    graph = sum((a*skew(powers[i],powers[j]) for (i,j),a in coeff.items()),sp.eye(16))
    _, exterior = pair_bases()
    twist2 = sp.kronecker_product(identity,twist)
    relation = twist2*graph*exterior
    derivatives = [twist2*skew(powers[i],powers[j])*exterior for i,j in combinations(range(4),2)]
    for j in range(16):
        direction = sp.eye(16)[:,j].reshape(4,4)
        dpow = [sp.zeros(4)]
        for k in range(1,4):
            dpow.append(dpow[-1]*jordan+powers[k-1]*direction)
        dtwist = sum((p*m for p,m in zip(poly,dpow)),sp.zeros(4))
        dgraph = sum((a*(skew(dpow[i],powers[j])+skew(powers[i],dpow[j]))
                      for (i,j),a in coeff.items()),sp.zeros(16))
        derivatives.append((sp.kronecker_product(identity,dtwist)*graph+twist2*dgraph)*exterior)
    return relation, derivatives


def lift(vector,free):
    matrix = sp.zeros(16,6)
    for j in range(6):
        for i,row in enumerate(free):
            matrix[row,j] = vector[10*j+i]
    return matrix


def minor_gcd(matrix,p,q):
    divisor = 0
    for rows in combinations(range(matrix.rows),matrix.cols):
        poly = sp.Poly(matrix[rows,:].det(),p,q)
        divisor = sp.gcd(divisor,poly.clear_denoms()[1].primitive()[1].as_expr())
    return sp.Poly(divisor,p,q).monic()


def main():
    relation, derivatives = quantum_parameters()
    data = build_tangent_data(relation,derivatives)
    theta, orbit, quantum = data['theta'],data['orbit'],data['parameters']
    base = orbit.row_join(quantum[:,3:6])
    tangent = theta.to_DM().nullspace().to_Matrix().T
    assert [m.to_DM().rank() for m in (data['mu'],theta,orbit,base,quantum)] == [44,40,12,15,18]
    assert (theta*quantum).is_zero_matrix
    missing = [j-quantum.cols for j in quantum.row_join(tangent).to_DM().rref()[1] if j>=quantum.cols]
    transversal = [j-base.cols for j in base.row_join(quantum).to_DM().rref()[1] if j>=base.cols]
    assert len(missing)==2 and len(transversal)==3
    free = [4*i+j for i,j in data['normal2_words']]
    normal = [mu_matrix(lift(tangent[:,j],free)) for j in missing]
    along = [mu_matrix(derivatives[j]) for j in transversal]
    mu = data['mu']
    cols = mu.to_DM().rref()[1]
    rows = mu[:,cols].T.to_DM().rref()[1]
    inverse = mu.extract(rows,cols).inv()
    cokernel = theta.T.to_DM().nullspace().to_Matrix()

    def hessian(a,b):
        second = a[:,cols]*inverse*b[rows,:]+b[:,cols]*inverse*a[rows,:]
        return cokernel*vectorize(data['quotient3']*second*data['syzygies'])

    pure = [hessian(a,b) for a,b in combinations_with_replacement(normal,2)]
    mixed = [hessian(a,b) for a in normal for b in along]
    full = sp.Matrix.hstack(*pure,*mixed).to_DM()
    reduced, pivots = full.rref()
    assert len(pivots)==5
    blocks = reduced.to_Matrix()[:5,:]
    p,q = sp.symbols('p q')
    cross = sp.Matrix.hstack(*(p*blocks[:,3+i]+q*blocks[:,6+i] for i in range(3)))
    square = (p*p*blocks[:,0]+2*p*q*blocks[:,1]+q*q*blocks[:,2])/2
    assert minor_gcd(cross,p,q).is_one
    four = minor_gcd(cross.row_join(square),p,q)
    factors = four.factor_list()[1]
    assert sorted((poly.total_degree(),mult) for poly,mult in factors) == [(1,1),(1,3)]
    print('PASS: quantum ranks 12,15,18,20; transverse minor gcd degrees 0 and 4 (1+3).')


if __name__ == '__main__':
    main()
