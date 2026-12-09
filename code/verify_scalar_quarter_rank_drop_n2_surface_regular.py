"""Native quartic graph and uniform Koszul filtration on the transverse N2 surface."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_rank_drop_transverse_nets import PAIRS, fixed


t, k, s = sp.symbols("t k s")
a, b, c, d = sp.eye(4).columnspace()
i = sp.I
h = i*t*(t-1)/(4*k*(t+1))


def product(u, v):
    return u*v.T


def sym(u, v):
    return product(u,v)+product(v,u)


def comm(u, v):
    return product(u,v)-product(v,u)


def forms():
    return [
        sym(a,b)/2+i*comm(a,c)/(2*t),
        sym(a,c)/2+i*t*comm(a,b)/2,
        sym(a,d)/2+h*comm(b,c),
        sym(b,c)/2+i*k*comm(a,d)/t,
        i*s*(t-1)*(comm(a,b)+comm(a,c)/t)/2
        +(1+i)*product(b-c,d)/2+(1-i)*product(d,b-c)/2,
        product(a,a)+product(d,d)-2*s*h*comm(b,c),
    ]


def check_chart():
    C,D = sp.symbols("C D")
    B = -C-2*k-2*k/t
    F = t**2*(t-1)*(D**2-C**2)+4*k*t*C+4*k**2*(t+1)
    scaled = F/(t**2*(t-1))
    base = C+2*k/t
    assert sp.cancel(scaled-D**2+base*(C-2*k*(t+1)/(t*(t-1))))==0
    assert sp.cancel((D**2-B**2-2*B*k)-scaled+2*k*(t+1)*base/(t-1))==0
    Y = 4*k/((t-1)*(1-s**2))
    params = {C:Y-2*k/t,D:s*Y}
    assert sp.cancel(F.subs(params))==0
    assert sp.cancel((D/base).subs(params))==s
    assert sp.cancel(Y.subs(s,D/base)-base+base*scaled/(D**2-base**2))==0
    return B.subs(params), C.subs(params), D.subs(params)


def check_native(rows):
    B,C,D = check_chart()
    phases = {1:B,2:t,4:-D/2,5:k,7:C,8:1,11:D}
    model = fixed(2,(0,0,1))
    frame = model["frame"]
    flat = sp.Matrix.hstack(*[sp.Matrix(list(m)) for m in rows])
    inds = list(frame.T.rref()[1])
    graph = frame[inds,:].inv()*flat[inds,:]
    assert (frame*graph-flat).applyfunc(sp.cancel)==sp.zeros(16,6)
    assert graph[:6,:]==sp.eye(6)
    source = sp.zeros(12)
    entries = model["kernel"]*sp.Matrix([phases.get(j,0) for j in range(12)])
    for (j,l),value in zip(PAIRS,entries):
        source[j,l],source[l,j] = value,-value
    ss = source[:6,:6]
    assert sp.cancel(ss.det(method="domain-ge")-64*k**4*(t+1)**2/((s*s-1)**2*(t-1)**4))==0
    assert (graph*ss*graph.T-source).applyfunc(sp.cancel)==sp.zeros(12)


def rank(m):
    return DomainMatrix.from_Matrix(m, extension=True).to_field().rank()


def allowed_unit(value):
    value = sp.factor(value)
    factors = value.as_powers_dict()
    part = sp.prod(f**factors.get(f,0) for f in (t,k,t-1,t+1))
    constant = sp.cancel(value/part)
    return constant!=0 and not constant.free_symbols


def check_flag(rows):
    def left(v):
        return sp.Matrix.vstack(*[v.T*q for q in rows])
    def right(v):
        return sp.Matrix.vstack(*[v.T*q.T for q in rows])
    for vectors,n2,n3 in [([b],3,3),([c],3,3),([b,c],5,4),([c,d],5,4)]:
        for m,n in [(sp.Matrix.hstack(*map(left,vectors)),n2),
                    (sp.Matrix.vstack(*map(right,vectors)),n3)]:
            assert rank(m)==n
            sample = m.subs({t:2,k:1,s:0})
            jj = list(sample.rref()[1])
            ii = list(sample[:,jj].T.rref()[1])
            assert len(ii)==n and allowed_unit(m.extract(ii,jj).det(method="domain-ge"))
    assert left(b)*b==left(c)*c==sp.zeros(6,1)
    for old,z,target in [(b,c,[c,d]),(c,d,[b,c])]:
        assert rank(left(old).row_join(left(z)*sp.Matrix.hstack(*target)))==3
    q = rows[5]+2*s*rows[2]
    assert q*b==q*c==sp.zeros(4,1) and q==q.T
    assert q.extract([0,3],[0,3]).det()==1-s**2


if __name__=="__main__":
    rows = forms()
    check_native(rows)
    check_flag(rows)
    print("PASS bijective N2 surface chart, complete native quartic flattening, all closed Koszul flags")
