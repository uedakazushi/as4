"""Identify primitive-scalar boundary families using transverse parents at regular points."""
from itertools import combinations, product
from pathlib import Path
import json

import sympy as sp

from scalar_quarter_fixed_projection_kernel import Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_moduli_nil22_retwists import theta_ranks
from verify_scalar_large_commutators import K as WEDGES

ROOT = Path(__file__).resolve().parents[1]
PAIRS = list(combinations(range(12), 2))
FREE = [0, 2, 3, 4, 10, 11, 12, 13, 14, 16, 17, 31]


def frame_kernel(quadrics, count, free=None):
    """Reconstruct the normalized kernel directly from all cyclic equations."""
    frame = sp.Matrix.hstack(*(tensor_quad(q) for q in quadrics), *(sp.I*q for q in WEDGES))
    columns = sp.Matrix.hstack(*[(frame[:,i]*frame[:,j].T-frame[:,j]*frame[:,i].T).reshape(256,1)
                                for i,j in PAIRS])
    rotated = [64*d+16*a+4*b+c for a,b,c,d in product(range(4),repeat=4)]
    constraints = (columns[rotated,:]+sp.I*columns).to_DM().convert_to(sp.QQ_I)
    kernel = constraints.nullspace().transpose()
    assert kernel.shape == (66,count)
    if free is None:
        free = list(kernel.transpose().rref()[1])
    normalized = kernel*kernel.extract(free,list(range(count))).inv()
    return frame, normalized.to_Matrix(), free


def skew_matrix(coords):
    skew = sp.zeros(12)
    for (i,j), value in zip(PAIRS,coords):
        skew[i,j],skew[j,i] = value,-value
    return skew


def matrices(frame, skew):
    assert skew[:6,:6].det() != 0 and skew.rank() == 6
    basis = (frame*skew[:,:6]).to_DM().convert_to(sp.QQ_I)
    return (frame*skew*frame.T).applyfunc(sp.expand), basis


def balanced(projection, phase):
    x,y,u,w = projection
    a,b,c,d = Y
    quadrics = [a*b,a*d,b*d-a*a,c*d,d*d-a*c,x*a*a+y*a*c+u*b*b+b*c+w*c*c]
    frame,kernel,_ = frame_kernel(quadrics,12,FREE)
    return matrices(frame,skew_matrix(kernel*sp.Matrix(phase)))


def six_words(top, u, v, s, t):
    tensor = sp.kronecker_product
    assert sp.Matrix.hstack(u,v,s,t).det() != 0
    for a,b in [(u,v),(s,t)]:
        assert (top*tensor(a,a)).applyfunc(sp.expand) == sp.zeros(16,1)
        assert (top*(tensor(a,b)-sp.I*tensor(b,a))).applyfunc(sp.expand) == sp.zeros(16,1)
    words = sp.Matrix.hstack(*(tensor(a,b) for a,b in [(u,s),(u,t),(s,u),(s,v),(u,v),(s,t)]))
    gram = (words.T*top*words).applyfunc(sp.expand)
    assert gram.det() != 0
    return gram[0,1],gram[2,3],gram[4,5]


def three_point_frame():
    a,b,c,d = Y
    return frame_kernel([a*b-d*d,a*c-d*d,b*c-d*d,a*d,b*d,c*d],15)[:2]


def three_point_surface():
    frame, kernel = three_point_frame()
    # (r,s,T,A)=(-7,-5,5,15i), in the twelve low entries of the surface.
    r,s,T,A = map(sp.sympify,(-7,-5,5,15*sp.I))
    e = r-s-1
    assert T*T == r*r-s*s+1 and A*A == -8*s*s*e*e/((r-s)*(s+1))
    u = (T+e)/(4*s*(r-s)*e)
    c = ((r+1)*T-r*r-r*s+2*r+2*s*s+s-1)/(8*s*e)
    j = -sp.S.One/4-(r-s)*u/2
    h = c+sp.S.Half-(r-s)*u/2+1/(A*A*u)
    p = r*(1+2*j+2*c)/(s+1)
    v = [1,r,A*u,A*p,A*(2*c+1),A*c,s,-A*u,2*A*h,A*(h+j+c+sp.S.One/4),A*h,0,0,A*j,0]
    X, Yblock = [0,1,2,6,7,9], [3,4,5,8,10,11]
    skew = skew_matrix(kernel*sp.Matrix(v))
    high = skew.extract(Yblock,X)*skew.extract(X,X).inv()*skew.extract(X,Yblock)
    v[11],v[12],v[14] = high[0,1],high[0,2],high[1,2]
    return matrices(frame,skew_matrix(kernel*sp.Matrix(v)))


def one_zero_corner(frame,kernel):
    """All parameters in the one-zero row of the three simple point table."""
    u=sp.Symbol("u",nonzero=True)
    low=(4*u*u+1)**2/(16*u**3)
    coordinates=(0,1,low,2*u,-1/(2*u),(8*u*u+1)/(4*u),1,-low,-1/(2*u),2*u,
                 -1/(4*u),(4*u*u-1)**2/(8*u*u),-(80*u**4+8*u*u+1)/(32*u**4),
                 (4*u*u+1)/(4*u),4*u*u+1)
    alternating = skew_matrix(kernel*sp.Matrix(coordinates))
    w=(frame*alternating*frame.T).applyfunc(sp.cancel)
    a,b,c,d=sp.eye(4).columnspace()
    p,q,s,t=a,b+c,b,d-2*u*(a+c)
    xy=sp.kronecker_product
    assert sp.Matrix.hstack(p,q,s,t).det()!=0
    for j,k in [(p,q),(s,t)]:
        assert (w*xy(j,j)).applyfunc(sp.cancel)==sp.zeros(16,1)
        assert (w*(xy(j,k)-sp.I*xy(k,j))).applyfunc(sp.cancel)==sp.zeros(16,1)
    words=sp.Matrix.hstack(*[xy(j,k) for j,k in [(p,s),(p,t),(s,p),(s,q),(p,q),(s,t)]])
    restricted=(words.T*w*words).applyfunc(sp.cancel)
    def pf(indices):
        if not indices:return 1
        return sum((-1)**(j+1)*restricted[indices[0],indices[j]]*
                   pf(indices[1:j]+indices[j+1:]) for j in range(1,len(indices)))
    assert sp.cancel(pf(tuple(range(6)))+(4*u*u+1)**3/(128*u**4))==0


def fourth_form():
    # Scale A_e by diag(1,e,e^{-2},e^{-1}) and its top by e^2.
    e = sp.Symbol("e")
    weights = [-1,1,0,3,2,1]+[a+b for a,b in combinations([0,-1,2,1],2)]
    v = [0,-1,0,0,sp.S.Half,0,0,e,1,0,1,0]
    scaled = []
    for k, coord in zip(FREE,v):
        i,j = PAIRS[k]
        scaled.append(sp.cancel(coord*e**(2-weights[i]-weights[j])))
    fourth = [coord.subs(e,0) for coord in scaled]
    assert fourth == [0,-1,0,0,sp.S.Half,0,0,1,1,0,1,0]
    _,R = balanced((0,1,0,0),fourth)
    a,b,c,d = range(4)
    i = sp.I
    rules = [
        {(a,b):1,(b,a):-i}, {(d,a):1,(a,d):-i},
        {(d,b):1,(b,d):i,(a,a):-(1+i)}, {(c,d):1,(d,c):-i},
        {(c,a):1,(a,c):-i,(d,d):-(1-i)}, {(c,b):1,(b,c):-i,(a,a):1-i,(a,d):-2},
    ]
    known = sp.Matrix([[rule.get(word,0) for rule in rules] for word in product(range(4),repeat=2)])
    swap = [3,2,1,0]
    exchanged = R.extract([4*swap[a]+swap[b] for a,b in product(range(4),repeat=2)],list(range(6)))
    assert exchanged.hstack(known.to_DM().convert_to(sp.QQ_I)).rank() == 6


def main():
    file = ROOT / "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json"
    surface = json.loads(file.read_text())
    x,r = sp.symbols("x r")
    model = [sp.sympify(q).subs({x:3,r:1}) for q in surface["u"]]
    third = [6,-2,-2,-2,0,1,-1,sp.S.Half,0,sp.Rational(3,4),1,sp.S.Half]
    a,b,c,d = sp.eye(4).columnspace()
    for (top,R), flags in [
        (balanced((3,2,1,0),model), (c,a-2*b+d,b-c,-2*b+d)),
        (balanced((1,sp.S.Half,0,0),third), (b,d-c,c,b-2*a)),
        (three_point_surface(), (a,sp.I*(b+c)/4+d,b,-7*sp.I*(a+c)/2+d)),
    ]:
        assert all(six_words(top,*flags))
        assert theta_ranks(R) == (44,42)
    marked = [0,-1,0,0,sp.S.Half,0,0,2,1,0,1,0]
    top,R = balanced((0,2,1,0),marked)
    defect = sp.Matrix([[top[4*j+a,4*b+c]-top[4*j+c,4*a+b] for j in range(4)]
                        for a,b,c in product(range(4),repeat=3)])
    assert (defect*(c-b)).applyfunc(sp.expand) == sp.zeros(64,1)
    assert theta_ranks(R) == (44,42)
    one_zero_corner(*three_point_frame())
    fourth_form()
    print("three transverse parent charts, four regular intersections, cyclic contraction and fourth-form specialization verified")


if __name__ == "__main__":
    main()
