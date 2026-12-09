"""Entire raw positive-positive rank-six locus for the U111 main projection."""
from itertools import combinations

from flint import fmpq_mpoly_ctx

import verify_scalar_quarter_u111_main_nil_pairings as base
from scalar_quarter_u111_positive_phase_graph import marked_chart,primitive


def positive_root():
    R = fmpq_mpoly_ctx.get(('x','y','a','h')+tuple('t'+str(i) for i in range(12)))
    x,y,a,h,*v = R.gens()
    z,o = R.constant(0),R.constant(1)
    v[10],v[5] = o,-a
    v[3] = x*(v[5]+v[8])-y*(v[10]+v[11])-2*v[7]-2*h
    word = []
    for j,(q,r,t) in enumerate(zip(*[base.word(2,i) for i in (0,1,3)])):
        f = q.compose(x,y)+a*r.compose(x,y)+h*t.compose(x,y)
        word.append(-f if j<6 else f)
    matrix = base.matrix()
    def relation(i):
        return sum((q*sum((g.compose(x,y)*t for g,t in zip(r,v)),z)
                    for q,r in zip(word,matrix[i])),z)
    assert relation(2)==4*(y*a+a*h-1)
    assert relation(4)==-4*(x*a-a*a+h)


def distinct_roots():
    ring,_,_,P,Q = marked_chart(True)
    a,b,x,e,u,w = ring.gens()
    c1,c2 = 1+a*a*b,1+a*b*b
    pole = a-e*b-w
    gates = (a,b,a-b,e)
    assert primitive([P],gates)[0]==(c1-e*c2)*pole**2
    pairs = list(combinations(range(6,12),2))
    B1,B2 = (primitive([Q[pairs.index(q)]],gates+(pole,))[0] for q in ((7,11),(9,10)))
    assert B1==c1+e*c2
    assert 4*B2==(c1-e*c2)*w+2*e*(2*a*a*b*b+a+b)
    assert a*c2+b*c1==2*a*a*b*b+a+b


def same_root():
    ring,phase,C,P,Q = marked_chart(False)
    a,x,e,u,w = ring.gens()
    zero,one = ring.constant(0),ring.constant(1)
    da = 2*a**3-a*a*x+1
    K = 6*a**6*e-2*a**6-6*a**5*x*e-2*a**5*w+a**4*x*x*e+a**4*x*x+2*a**3*e-2*a*a*x*e+2*a*a*u-2*a*a*w-e+1
    assert P==64*a**6*(e-1)*(e+1)*da*K
    pairs = list(combinations(range(6,12),2))
    gates = (a,e)
    special = primitive([Q[pairs.index((7,11))]],gates)[0]
    assert not special%((e*e+1)*da*K)
    assert (special/((e*e+1)*da*K)).is_constant() and special
    em = e*e+1
    Q = [(primitive([f],gates)[0]%em)/da for f in Q]
    # u now denotes the discrepancy in the proposed affine coordinate.
    shift = (x-a)*(a**3*(-1-e)+a*a*x-e)
    fixed = a*a*(x-a)*w-shift
    def change(f):
        return f.compose(a,x,e,u+fixed,w)%em
    L = change(K)
    N = a*a*(w*w+(e-1)*(x-a)*w)-e*(2*a**4-3*a**3*x+a*a*x*x+3*a-x)
    def coefficient(f,i,j):
        return ring.from_dict({m[:3]+(0,0):b for m,b in f.to_dict().items() if m[3:]==(i,j)})
    transformed = [change(q) for q in Q]
    f,g = transformed[1],transformed[5]
    comb = ((f*coefficient(g,0,2)-g*coefficient(f,0,2))%em)*(6*(e-1))
    assert not (comb-u*a*a*da*L)%em
    assert coefficient(g,0,2)==-da*a*a/3
    for q in transformed:
        r = q.compose(a,x,e,zero,w)
        assert not (a*a*r-coefficient(q,0,2)*N)%em
    Pline = L.compose(a,x,e,zero,w)
    assert (N.resultant(Pline,4)%em)==-2*e*a*a*da**4
    assert (coefficient(N,0,1)**2-4*coefficient(N,0,2)*coefficient(N,0,0))%em==2*e*a*a*(3*a-x)*(a**3-a*a*x+2)


if __name__=='__main__':
    positive_root()
    distinct_roots()
    same_root()
    print('PASS: all U111 main (+,+) rank-six stars are two Gaussian length-two covers of the simple marked cubic roots.')
