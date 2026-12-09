"""Exact finite certificate for the three-generator core at the W0 curve s=1.

This verifies the change of basis, its six quadratic relation planes, the
central quaternion quadratic, and the cubic/quartic conditions needed by
cor:scalar-minus-ternary-full-cubic-test.  It is not a test of every source
coefficient or of the complete AS4 classification.
"""
import json
from itertools import product
import sympy as sp
from sympy.polys.domains import QQ_I
from sympy.polys.matrices import DomainMatrix

I = sp.I
Q = sp.Rational

def rank(matrix):
    return DomainMatrix.from_Matrix(matrix.applyfunc(sp.expand)).convert_to(QQ_I).rank()

def word_multiples(relations, n, degree):
    columns = []
    for position in range(degree - 1):
        for left in product(range(n), repeat=position):
            for right in product(range(n), repeat=degree - position - 2):
                for j in range(relations.cols):
                    vector = sp.zeros(n**degree, 1)
                    for a, b in product(range(n), repeat=2):
                        index = 0
                        for letter in left + (a, b) + right:
                            index = n * index + letter
                        vector[index] = relations[n * a + b, j]
                    columns.append(vector)
    return sp.Matrix.hstack(*columns)

def curve_point_one():
    coefficients = [
        [{(3,3):1,(0,1):1,(1,0):-1},
         {(3,0):1,(0,3):-I}, {(3,1):1,(1,3):I},
         {(2,0):1,(0,2):1,(1,1):-1},
         {(2,1):1,(1,2):1}, {(2,2):1,(0,0):1}],
        [{}, {(1,1):-(1+I)/2,(2,0):I}, {(2,1):1}, {},
         {(3,0):I}, {(3,1):1}],
        [{(2,2):-I/2}, {}, {}, {(1,0):I},
         {(2,0):(-1+I)/2}, {(2,1):(1+I)/2}],
        [{(3,1):(1-I)/2}, {(1,0):-(1+I)/2},
         {(1,1):Q(1,2)}, {}, {}, {(3,0):-I/2}],
        [{(2,1):Q(1,2)}, {}, {}, {}, {}, {(2,0):(1-I)/4}],
    ]
    relations = sp.zeros(16, 6)
    for row in coefficients:
        for j, relation in enumerate(row):
            for (a, b), coefficient in relation.items():
                relations[4*a+b, j] += coefficient
    return relations

def certificate():
    # Old generators (x,y,z,t), new generators (v,x,y,q).
    g = sp.Matrix.hstack(
        sp.Matrix([0,1,-I,1+I]), sp.Matrix([1,0,0,0]),
        sp.Matrix([0,1,0,0]), sp.Matrix([0,0,1,1-I]))
    new_relations = sp.kronecker_product(g.inv(), g.inv()) * curve_point_one()
    K = sp.Matrix([[0,1,1],[1,(-1+I)/2,0],[1,0,-4]])
    theta = K.adjugate()
    wedges = [(2,3),(3,1),(1,2)]
    quaternion_relations = sp.zeros(16,3)
    for j in range(3):
        quaternion_relations[j+1,j] = 1
        quaternion_relations[4*(j+1),j] = 1
        for k,(a,b) in enumerate(wedges):
            quaternion_relations[4*a+b,j] -= K[j,k]
            quaternion_relations[4*b+a,j] += K[j,k]
    central_quadratic = sp.zeros(16,1)
    central_quadratic[0] = 1
    for a,b in product(range(3),repeat=2):
        central_quadratic[4*(a+1)+(b+1)] = -theta[a,b]
    # Column order matches the three residual relations after removing
    # the anticommutator columns and putting v^2=theta.
    core = sp.Matrix([
        [-2-2*I,0,0], [4+4*I,0,0], [(1-I)/2,-1,0],
        [4-4*I,0,0], [-1,0,1], [0,2,-1+I],
        [(1+I)/2,-1,-I], [0,-2*I,1+I], [-2,0,0]])
    horizontal = sp.zeros(16,3)
    for a,b in product(range(3),repeat=2):
        horizontal[4*(a+1)+(b+1),:] = core[3*a+b,:]
    horizontal[:,0] += central_quadratic
    reconstructed = quaternion_relations.row_join(horizontal)
    assert rank(new_relations) == rank(reconstructed) == 6
    assert rank(new_relations.row_join(reconstructed)) == 6
    # Verify the asserted quadratic is central already in the algebra
    # defined by the three quaternion anticommutator relations.
    universal_cubic = word_multiples(quaternion_relations,4,3)
    universal_rank = rank(universal_cubic)
    for a in range(4):
        commutator = sp.zeros(64,1)
        for w in range(16):
            commutator[4*w+a] += central_quadratic[w]
            commutator[16*a+w] -= central_quadratic[w]
        assert rank(universal_cubic.row_join(commutator)) == universal_rank
    cubic = word_multiples(core,3,3)
    quartic = word_multiples(core,3,4)
    assert rank(core) == 3
    assert rank(cubic) == 17
    assert rank(quartic) == 66
    # Explicit nonzero cyclic generator of (V tensor R) cap (R tensor V).
    top = sp.zeros(27,1)
    entries = {
        (0,0,2):2+2*I,(0,1,2):-4-4*I,(0,2,0):2+2*I,
        (0,2,1):-4+4*I,(1,0,2):-4+4*I,(1,1,1):8,
        (1,2,0):-4-4*I,(2,0,0):2+2*I,(2,0,1):-4-4*I,
        (2,1,0):-4+4*I,(2,2,2):2}
    for (a,b,c), value in entries.items(): top[9*a+3*b+c] = value
    left_contractions = sp.Matrix(9,3,lambda w,a:top[9*a+w])
    right_contractions = sp.Matrix(9,3,lambda w,a:top[3*w+a])
    assert rank(left_contractions) == rank(right_contractions) == 3
    assert rank(core.row_join(left_contractions)) == 3
    assert rank(core.row_join(right_contractions)) == 3
    assert all(top[9*a+3*b+c] == top[9*c+3*a+b]
               for a,b,c in product(range(3),repeat=3))
    # The quadratic dual is computed from the actual curve relations.
    primal = curve_point_one()
    dual = DomainMatrix.from_Matrix(primal.T).convert_to(QQ_I).nullspace().to_Matrix().T
    assert rank(dual) == 10
    dual_cubic_relations = word_multiples(dual,4,3)
    assert rank(dual_cubic_relations) == 60
    q3 = DomainMatrix.from_Matrix(dual_cubic_relations.T).convert_to(QQ_I).nullspace().to_Matrix()
    assert q3.shape == (4,64)
    # E_4 = (E_3 tensor L) / image(L^2 tensor R_dual).
    rel4 = sp.zeros(16,160)
    for prefix,j,pair in product(range(16),range(10),range(16)):
        coefficient = dual[pair,j]
        if coefficient == 0: continue
        word = 16*prefix+pair
        for a in range(4):
            rel4[4*a+word%4,10*prefix+j] += q3[a,word//4]*coefficient
    assert rank(rel4) == 15
    e4_quotient = DomainMatrix.from_Matrix(rel4.T.applyfunc(sp.expand)).convert_to(QQ_I).nullspace().to_Matrix()
    assert e4_quotient.shape == (1,16)
    q4 = (e4_quotient*sp.kronecker_product(q3,sp.eye(4))).applyfunc(sp.expand)
    # E_5 = (E_4 tensor L) / image(L^3 tensor R_dual).
    rel5 = sp.zeros(4,640)
    for prefix,j,pair in product(range(64),range(10),range(16)):
        coefficient = dual[pair,j]
        if coefficient == 0: continue
        word = 16*prefix+pair
        rel5[word%4,10*prefix+j] += q4[0,word//4]*coefficient
    assert rank(rel5) == 4
    return {
        "field":"Q(i)","curve_parameter":1,
        "change_of_basis_determinant":str(sp.simplify(g.det())),
        "reconstructed_relation_rank":6,"equal_relation_planes":True,
        "quaternion_matrix":str(K),"central_quadratic_verified":True,
        "quadratic_dual_dimensions":{"degree_three":4,"degree_four":1,"degree_five":0},
        "core_relation_rank":3,"core_degree_three":10,"core_degree_four":15,
        "cubic_top_cyclic":True,"left_right_contraction_ranks":[3,3],
        "scope":"Finite three-generator AS criterion at the semisimple curve point; source-wide AS proof is in the manuscript."
    }

if __name__ == "__main__":
    print(json.dumps(certificate(),ensure_ascii=False,indent=2))
