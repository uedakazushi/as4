"""Length-nine transverse slice in the degree-three determinantal scheme."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_jordan31_cy import invariant_basis
from verify_moduli_nil22_retwists import theta_ranks

P = 101
FIELD = sp.GF(P)
DIRECTIONS = (
    (71,84,18,47,43,7,25,65,43,51,2,84,28,54,14,54,69,79),
    (0,79,56,20,26,73,9,87,87,11,7,65,11,56,84,17,40,71),
)


def matrix(values, rows, cols):
    return DomainMatrix.from_dok(
        {ij: FIELD(v) for ij,v in values.items() if v}, (rows,cols), FIELD
    ).to_sparse()


def zeros(rows,cols):
    return DomainMatrix.zeros((rows,cols),FIELD)


def column(entries):
    return matrix({(i,0): x for i,x in enumerate(entries)},len(entries),1)


def reshape(value,rows,cols):
    old = value.shape[1]
    return matrix({divmod(old*i+j,cols):x for (i,j),x in value.to_dok().items()},rows,cols)


def kernel(value):
    reduced,pivots = value.rref()
    free = [j for j in range(value.shape[1]) if j not in pivots]
    sub = reduced.extract(range(len(pivots)),free).to_dok()
    entries = {(free[j],j):1 for j in range(len(free))}
    entries.update({(pivots[i],j):-x for (i,j),x in sub.items()})
    return matrix(entries,value.shape[1],len(free))


def sampled_relations():
    blocks = invariant_basis()
    parameters = [[0,3,-6,3,0,11], [0,0,0,17,0,19], [23,29]]
    tensor = blocks[0][:,1]+sum((block*sp.Matrix(v) for block,v in zip(blocks[1:],parameters)),
                                 sp.zeros(256,1))
    exterior = sp.Matrix.hstack(*[sp.eye(16)[:,4*i+j]-sp.eye(16)[:,4*j+i]
                                  for i in range(4) for j in range(i+1,4)])
    nil = sp.zeros(4)
    nil[0,1] = nil[1,2] = 1
    source = tensor.reshape(16,16)*exterior
    twist = sp.kronecker_product(sp.eye(4),(-nil/4).exp())*source
    assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.QQ)) == (44,42)
    return matrix({(i,j):int(x.p)*pow(int(x.q),-1,P) for (i,j),x in twist.todok().items()},16,6)


def multiplication(relations):
    entries = {}
    for (word,j),x in relations.to_dok().items():
        for i in range(4):
            entries[16*i+word,6*i+j] = x
            entries[4*word+i,24+4*j+i] = x
    return matrix(entries,64,48)


def slice_setup(relations):
    mu = multiplication(relations)
    rows = mu.transpose().rref()[1]
    cols = mu.rref()[1]
    assert len(rows) == len(cols) == 44
    inverse = mu.extract(rows,cols).inv()
    left = kernel(mu.transpose()).transpose()
    right = kernel(mu)
    free = [j for j in range(16) if j not in relations.transpose().rref()[1]]
    changes = [multiplication(matrix({(word,j):1},16,6)) for j in range(6) for word in free]
    flattened = [reshape(left*delta*right,80,1) for delta in changes]
    tangent = flattened[0].hstack(*flattened[1:])
    pivrows = tangent.transpose().rref()[1]
    pivcols = tangent.rref()[1]
    assert len(pivrows) == len(pivcols) == 42
    solve = tangent.extract(pivrows,pivcols).inv()
    directions = [kernel(tangent)*column(coords) for coords in DIRECTIONS]
    assert directions[0].hstack(directions[1]).rank() == 2
    return rows,cols,inverse,left,right,changes,tangent,pivrows,pivcols,solve,directions


def local_lengths():
    rows,cols,inverse,left,right,changes,tangent,pivrows,pivcols,solve,directions = (
        slice_setup(sampled_relations())
    )
    coefficients = {}
    lifts = {}
    equations = {}
    lengths = []
    for degree in range(1,6):
        for index in [(j,degree-j) for j in range(degree+1)]:
            prior = zeros(64,4)
            for xy,delta in coefficients.items():
                difference = (index[0]-xy[0],index[1]-xy[1])
                if difference in lifts:
                    prior += delta*lifts[difference]
            target = -reshape(left*prior,80,1)
            if degree == 1:
                correction = directions[index.index(1)]
            else:
                solved = solve*target.extract(pivrows,[0])
                correction = matrix({(pivcols[j],0):x for (j,_),x in solved.to_dok().items()},60,1)
            equations[index] = tangent*correction-target
            delta = sum((changes[j]*x for (j,_),x in correction.to_dok().items()),zeros(64,48))
            coefficients[index] = delta
            values = -inverse*(delta*right+prior).extract(rows,range(4))
            lifts[index] = matrix({(cols[i],j):x for (i,j),x in values.to_dok().items()},48,4)

        monomials = list(equations)
        entries = {}
        for block,shift in enumerate([(i,j) for i in range(degree+1) for j in range(degree+1-i)]):
            for j,(x,y) in enumerate(monomials):
                shifted = (x-shift[0],y-shift[1])
                if shifted in equations:
                    entries.update({(80*block+i,j):a for (i,_),a in equations[shifted].to_dok().items()})
        ideal = matrix(entries,80*(degree+1)*(degree+2)//2,len(monomials))
        lengths.append(1+len(monomials)-ideal.rank())
    return lengths


if __name__ == "__main__":
    assert local_lengths() == [3,5,7,9,9]
    print("PASS: exact rational tangent 18; local slice lengths mod 101 equal 3,5,7,9,9.")
