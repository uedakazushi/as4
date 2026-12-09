"""Pure-a boundary on the first form, arbitrary ordinary ratio and y nonzero."""
from functools import reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx

from first_I_quadratic315_axis_source import AlgebraicCoefficient, axis_source, monic, project, strip


def check_zero():
    R,free,Q,_,_ = axis_source(True,False)
    assert free == (4,10,11)
    x,y,u,k,c,w,z,h = R.gens()
    s = u*u
    assert Q[10] == (x*y-s)*w-2*y*(s-1)**2*w*w-h
    assert 2*(Q[1]-(s+1)*Q[10]) == y*(4*s*(s-1)**2*w*w-y)
    Y = 4*s*(s-1)**2*w*w
    H = (x*Y-s)*w-2*Y*(s-1)**2*w*w
    src = [strip(f.compose(x,Y,u,k,c,w,z,H),[u,s-1,w]) for f in Q]
    a = src[3]
    B = fmpq_mpoly_ctx.get(('X','W','s'))
    X,W,S = B.gens()
    def compress(q):
        mon = list(q.monoms())
        total = {(m[0]+m[5])%3 for m in mon}
        parity = {m[2]%2 for m in mon}
        assert len(total)==len(parity)==1
        t,r = total.pop(),parity.pop()
        return strip(B.from_dict({(m[0],(m[0]+m[5]-t)//3,(m[2]-r)//2):v for m,v in q.to_dict().items()}),
                     [W,S,S-1])
    pair = [compress(src[i]*a.derivative(6)-a*src[i].derivative(6)) for i in (12,13)]
    assert pair[0]-pair[1] == -W*(S-1)**4


def check_nonzero():
    R,free,Q,_,_ = axis_source(False,False)
    assert free == (4,7,10)
    x,y,u,k,c,w,z,t = R.gens()
    sn = (k-1)*(k*k+3)
    sd = 2*k*(k**3+2*k+1)
    gate = u*u*sd-sn
    initial = []
    for i in (0,1,10):
        coef = [Q[i]-w*Q[i].derivative(5)-z*Q[i].derivative(6)+w*w*Q[i].derivative(5).derivative(5)/2,
                Q[i].derivative(5)-w*Q[i].derivative(5).derivative(5), Q[i].derivative(5).derivative(5)/2,
                Q[i].derivative(6)]
        assert Q[i] == sum((a*b for a,b in zip(coef,(1,w,w*w,z))),R.constant(0))
        initial.append(coef)
    def minor(idx):
        rows = [[v for j,v in enumerate(row) if j!=idx] for row in initial]
        a,b,c = rows
        return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    assert not minor(0)
    assert strip(minor(1),[u,u*u-1,k,k*k-1,y]) == monic(gate)
    assert sn.gcd(sd) == 1
    B = fmpq_mpoly_ctx.get(('k','X','Y','W','Z','T'))
    k,X,Y,W,Z,T = B.gens()
    sn,sd = (k-1)*(k*k+3),2*k*(k**3+2*k+1)
    units = [k,k-1,k+1,sn,sd,sn-sd,Y]
    one,zero = B.constant(1),B.constant(0)
    def descend(f):
        mlist = f.to_dict()
        yi = [-m[0]+m[1]-m[5]-m[6] for m in mlist]
        low = min(yi)
        n = max((m[2]+m[6]+m[7])//2 for m in mlist)
        blocks = {}
        for m,c in mlist.items():
            degree = -m[0]+m[1]-m[5]-m[6]-low
            exponent = m[2]+m[6]+m[7]
            assert degree%3 == exponent%2 == 0
            blocks.setdefault(exponent//2,{})[m[3],m[0],degree//3,m[5],m[6],m[7]] = c
        f = sum((B.from_dict(a)*sn**i*sd**(n-i) for i,a in blocks.items()),zero)
        return strip(f,units)
    rows = list(map(descend,Q))
    a,b = rows[1],rows[10]
    d = a.derivative(2)*b.derivative(4)-a.derivative(4)*b.derivative(2)
    an = a-Y*a.derivative(2)-Z*a.derivative(4)
    bn = b-Y*b.derivative(2)-Z*b.derivative(4)
    ny,nz = a.derivative(4)*bn-b.derivative(4)*an,b.derivative(2)*an-a.derivative(2)*bn
    ys,yd = ny/ny.gcd(d),d/ny.gcd(d)
    zs,zd = nz/nz.gcd(d),d/nz.gcd(d)
    g = k**5-k**4-9*k+1
    assert strip(yd*zd,units+[g]) == 1
    # The canceled solutions agree in the fraction field and their remaining
    # denominators are units everywhere outside g=0. Cross multiplication
    # by a second row pair covers possible canceled factors of d.
    minors = [rows[i].derivative(2)*rows[h].derivative(4)-rows[i].derivative(4)*rows[h].derivative(2)
              for i,h in combinations((0,1,10),2)]
    assert all(all(d<=0 for d in m.degrees()[1:]) for m in minors)
    assert strip(reduce(lambda p,q:p.gcd(q),minors),units+[g]) == 1
    assert all(not project(project(rows[i],2,ys,yd),4,zs,zd) for i in (0,1,10))
    extended = units+[yd,zd,ys]
    used = [strip(project(project(f,2,ys,yd),4,zs,zd),extended) for f in rows]
    v,w = used[8],used[9]
    F = strip(v.derivative(1)*w-w.derivative(1)*v,extended)
    res = []
    for a,b,anchor in ((3,4,v),(3,2,w)):
        h = strip(used[a]*used[b].derivative(5)-used[b]*used[a].derivative(5),extended)
        f = strip(h.resultant(anchor,1),extended)
        res.append(strip(F.resultant(f,3),extended))
    assert res[0].gcd(res[1]) == 1

    coeff = AlgebraicCoefficient(B,0,g)
    red = coeff.reduce
    assert not red(d)
    cond = red(rows[1].derivative(4)*rows[10]-rows[10].derivative(4)*rows[1])
    assert not (cond%W)
    cond = cond/W
    assert cond.degrees()[1] == 1
    lead = cond.derivative(1)
    xr = red(-coeff.inverse(lead)*(cond-X*lead))
    for pos,val in ((3,zero),(1,xr)):
        local = [coeff.evaluate(f,pos,val) for f in rows]
        q = local[1]
        cz = q.derivative(4)
        zr = red(-coeff.inverse(cz)*(q-cz*Z))
        gates = [Y] if pos==3 else [Y,W]
        local = [strip(coeff.evaluate(f,4,zr),gates) for f in local]
        eqs = [local[8],local[9]]+[strip(red(f*local[3].derivative(5)-local[3]*f.derivative(5)),gates)
                                     for f in local if f and f.degrees()[5]>0]
        eqs = [f for f in eqs if f]
        for f,h in combinations(eqs,2):
            if max(f.degrees()[2],h.degrees()[2]) <= 0:
                continue
            c = strip(red(f.resultant(h,2)),gates)
            if c and all(a <= 0 for a in c.degrees()[1:]):
                coeff.inverse(c)
                break
        else:
            raise AssertionError('no nonzero constant in the quintic field')


if __name__ == '__main__':
    check_zero()
    check_nonzero()
    print('PASS first form A=1,C=D=0 and y nonzero: no ordinary ratio, including zero')
