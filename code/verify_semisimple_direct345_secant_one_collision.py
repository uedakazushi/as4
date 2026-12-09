"""Right-ideal certificate for the collision 2a^2=1 on kappa=1."""
from functools import lru_cache
from itertools import product
import sympy as sp
from verify_semisimple_direct345_secant_one import (
    MonogenicFiniteExtension, Specialization, nullspace, relations,
)


def verify():
    t,h = sp.symbols("t h")
    # t=sqrt(2)+sqrt(3), z^2=(t^2-9)/4, h=z+3t.
    polynomial = t**4-10*t*t+1
    chain = sp.subresultants(polynomial,4*(h-3*t)**2-t*t+9,t)
    linear = sp.Poly(chain[-2],t)
    modulus = sp.Poly(chain[-1],h,domain=sp.QQ).monic()
    assert linear.degree()==1 and modulus.degree()==8 and modulus.is_irreducible
    field = MonogenicFiniteExtension(modulus)
    q = -field.convert(linear.TC())/field.convert(linear.LC())
    zz = field.generator-3*q
    a,c = (q-1/q)/4,(q*q-5)/4
    assert not (q**4-10*q*q+1) and 2*a*a==field.one and 2*c*c==field.convert(3)
    assert 4*zz*zz==q*q-9
    r = relations(sp.Integer(1),t,sp.Symbol('c'))
    C = sp.Symbol('c')
    def evaluate(expr):
        return sum((field.convert(v)*a**i*c**j for (i,j),v in sp.Poly(expr,t,C).terms()),field.zero)
    rel = [[evaluate(v) for v in r.row(i)] for i in range(16)]
    checks = Specialization(sp.QQ)
    check_flag(field,rel,checks,(field.one,-a,zz,q*(13-q*q)*zz/4))
    print("PASS kappa=1, 2a^2=1: eight-cycle, sixteen planes, right-kernel cycle")


def check_flag(field,rel,checks,seed):
    def kernel(rows):
        return [tuple(v) for v in nullspace(rows,field,checks)]
    def rank(rows,width):
        return width-len(kernel(rows)) if rows else 0
    def same(p,q):
        return len(p)==len(q)==rank(p+q,4)
    T = tuple(tuple(field.convert(int(i==j)) for j in range(4)) for i in range(4))
    empty = ()
    def dot(x,y):
        return sum((p*q for p,q in zip(x,y)),field.zero)
    @lru_cache(None)
    def mul(p,q):
        return [tuple(sum((v[i]*w[j]*rel[4*i+j][s] for i,j in product(range(4),repeat=2)),field.zero)
                      for s in range(6)) for v in p for w in q]
    def successor(p):
        rows = mul(p,T)
        return tuple(kernel(list(zip(*rows))))
    def rho(w):
        co, = kernel(mul(w,T))
        matrix = [[dot(rel[4*i+j],co) for j in range(4)] for i in range(4)]
        out = tuple(kernel(matrix))
        assert len(out)==2
        return out
    def colon(w,p):
        assert len(w)==2 and len(p)==1 and rank(w+p,4)==2
        v = next(v for v in w if rank(p+(v,),4)==2)
        normals = kernel(mul(p,T))
        return tuple(kernel([[dot(row,f) for row in mul((v,),T)] for f in normals]))
    @lru_cache(None)
    def dims(w):
        if not w:
            return (0,0,0,0,0)
        assert rank(w,4)==len(w)
        left = [tuple(v for row in mul((e,),w) for v in row) for e in T]
        return (0,len(w),rank(mul(w,T),6),rank(left,6*len(w)),1)
    def step(w,p,z):
        hw,hp,hz = map(dims,(w,p,z))
        assert hw[1]==hp[1]+1 and rank(w+p,4)==hw[1]
        assert rank(mul(p,T)+mul(w,z),6)==hp[2]
        assert tuple(x-y for x,y in zip((1,4,6,4,1),hz))==tuple(x-y for x,y in zip(hw[1:],hp[1:]))+(0,)
    x,y,z,w = [(v,) for v in T]
    for p,n in ((x,w),(w,y),(y,z),(z,x)):
        step(p,empty,n)
    orbit = [(seed,)]
    for _ in range(7):
        orbit.append(successor(orbit[-1]))
    for i,p in enumerate(orbit):
        step(p,empty,orbit[(i+1)%8])
    P = [orbit[i] for i in (0,4,7,3,1,5,6,2)]
    directions = [P[i]+P[i+1] for i in range(0,8,2)]
    A,B,D,F = directions
    G,H,J,K = map(rho,directions)
    # Eight initial planes. The first step defines another two-plane by its
    # degree-one colon. Its own colon returns to the initial collection.
    trace = [(A,P[1],P[4],J),(B,P[3],P[0],G),(D,P[5],P[7],K),(F,P[7],P[2],H),
             (G,x,w,B),(K,y,z,D),(J,w,y,A),(H,z,x,F)]
    for start,parent,second,target in trace:
        mid = colon(start,parent)
        step(start,parent,mid)
        step(mid,second,target)
    # Hyperplane completion uses the cycle B -> H -> D -> J -> B.
    for start,target in ((B,H),(H,D),(D,J),(J,B)):
        assert same(rho(start),target) and dims(start)==(0,2,5,4,1)


if __name__=="__main__":
    verify()
