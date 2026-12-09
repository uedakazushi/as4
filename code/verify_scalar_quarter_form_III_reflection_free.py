"""Check the absence of fixed rank-six pencils for every third-form parameter."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from scalar_quarter_fixed_projection_kernel import PAIRS, Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel

ROOT = Path(__file__).resolve().parents[1]
FORM = "scalar_quarter_two_point_balanced_nondeg_form_III_eight_plane_complete"


def pf_four(matrix, indices):
    a,b,c,d = indices
    return matrix[a,b]*matrix[c,d]-matrix[a,c]*matrix[b,d]+matrix[a,d]*matrix[b,c]


def zero_matrix(matrix):
    return all(sp.cancel(q) == 0 for q in matrix)


def original_pencil():
    lam = sp.Symbol("L", real=True)
    a,b,c,d = Y
    quadrics = [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*c+a*a+lam*a*c]
    original = reconstruct_unit_kernel(quadrics, (lam,), ())
    assert original["uniform_constraint_rank"] == 54
    data = json.loads((ROOT/"research_inputs"/(FORM+".json")).read_text())
    basis_data = ROOT/data["uniform_certificate"]
    assert sha256(basis_data.read_bytes()).hexdigest() == data["uniform_certificate_sha256"]
    atlas = next(h for h in json.loads(basis_data.read_text())["charts"] if h["chart"] == "v_one")
    x,y,u,w = sp.symbols("x y u w",real=True)
    symbols = dict(zip(("x","y","u","w"),(x,y,u,w)))
    kernel = sp.Matrix([[sp.sympify(z,locals=symbols).subs({x:1,y:lam,u:0,w:0}) for z in row]
                        for row in atlas["polynomial_kernel"]])
    free = atlas["compact_free_rows"]
    assert kernel[free,:] == sp.eye(12)
    assert zero_matrix(original["kernel"]*kernel[original["free_rows"],:]-kernel)

    v = sp.symbols("v:12")
    pencil = sp.zeros(12)
    for value,(i,j) in zip(kernel*sp.Matrix(v), PAIRS):
        pencil[i,j],pencil[j,i] = value,-value
    return lam,original["frame"],kernel,free,v,pencil


def check():
    lam,frame,kernel,free,v,pencil = original_pencil()
    reflection = sp.diag(1,1/lam,lam**2,lam)*sp.eye(4)[:,::-1]
    square = sp.kronecker_product(reflection,reflection)
    rows = frame.subs(lam,2).T.rref()[1]
    transform = (frame[rows,:].inv()*(square*frame)[rows,:]/lam).applyfunc(sp.cancel)
    assert zero_matrix(lam*frame*transform-square*frame)
    assert zero_matrix(transform**2-sp.eye(12))
    assert transform[:6,6:] == transform[6:,:6] == sp.zeros(6)
    assert transform[:6,:6].trace() == 2

    reflected = (transform*pencil*transform.T).applyfunc(sp.expand)
    action = sp.Matrix([reflected[PAIRS[i]] for i in free]).jacobian(v).applyfunc(sp.cancel)
    assert zero_matrix(sp.Matrix([reflected[i,j] for i,j in PAIRS])-kernel*action*sp.Matrix(v))
    assert zero_matrix(action**2-sp.eye(12)) and action.trace() == -2

    # Columns chosen at 3 are checked symbolically over the entire punctured line.
    def image(matrix, sign):
        p = matrix+sign*sp.eye(matrix.rows)
        columns = p.subs(lam,3).rref()[1]
        return p[:,columns]

    chosen = image(action,1)
    assert chosen.cols == 5 and sp.factor(chosen[[0,2,3,5,8],:].det()) == -1
    plus,minus = [image(transform.T,sign) for sign in (1,-1)]
    for matrix,ss in ((plus,4),(minus,2)):
        assert matrix.shape == (12,6)
        assert matrix[6:,:ss] == sp.zeros(6,ss)
        assert matrix[:6,ss:] == sp.zeros(6,6-ss)
    full = plus.row_join(minus)
    det = sp.factor(full.det())
    coeff,factors = sp.factor_list(sp.fraction(det)[0])
    assert coeff and all(f == lam for f,_ in factors)
    assert sp.cancel(sp.denom(det)/lam**sp.degree(sp.denom(det),lam)).is_Rational

    yy = sp.symbols("y:5")
    assignments = dict(zip(v,chosen*sp.Matrix(yy)))
    candidate = pencil.subs(assignments, simultaneous=True)
    assert zero_matrix(plus.T*candidate*minus)
    p,m = plus.T*candidate*plus,minus.T*candidate*minus
    unit = lam*yy[4]+yy[1]-yy[4]
    assert sp.cancel(m[0,1]+unit/lam) == 0
    normalize = {yy[1]:1-(lam-1)*yy[4]}
    quadrics = [pf_four(m,ix).subs(normalize) for ix in combinations(range(6),4)]
    large = pf_four(p,(0,1,2,3)).subs(normalize)
    h = 2*lam*yy[2]+1-2*yy[3]
    assert sp.cancel(quadrics[11]-(1-4*yy[3])*h/2) == 0
    first = {yy[2]:(2*yy[3]-1)/(2*lam)}
    assert sp.cancel(2*lam*quadrics[0].subs(first)-(8*yy[3]**2-4*yy[3]+1)) == 0
    assert sp.cancel(lam**2*quadrics[2].subs(first)-(2*yy[3]-1)**2) == 0
    quarter = {yy[3]:sp.Rational(1,4)}
    assert sp.cancel((quadrics[13]-lam*h*(4*lam**2*yy[2]+lam+4*yy[4])).subs(quarter)) == 0
    second = {**quarter, yy[2]:-(lam+4*yy[4])/(4*lam**2)}
    assert sp.cancel((4*quadrics[3]-large).subs(second)) == 0
    A,B,C,D,u,vv,w,xi,eta = sp.symbols("A B C D u vv w xi eta")
    multiplication = sp.Matrix([[0,B,0,0,u],[0,C,B,0,vv],[0,0,C,0,w],
                                [A,D,0,B,xi],[C,0,A,D,eta]])
    determinant = (A*D-B*C)*(u*C**2-vv*B*C+w*B**2)
    assert sp.expand(multiplication.det()-determinant) == 0
    print("PASS form III all nonzero parameters: no reflection-fixed rank-six pencil, all AS automorphisms scalar")


if __name__ == "__main__":
    check()
