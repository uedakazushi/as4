"""Direct reconstruction on the simultaneous y-chart of intersecting ordinary parents."""
from functools import cache
from itertools import combinations

import sympy as sp
from sympy.polys.fields import field
from sympy.polys.rings import ring

from scalar_quarter_b2s_intersecting_words import A, B, c, e, l, parent_data, phases


def check():
    base, r = field("r", sp.QQ_I)
    good = (r*(r**4-1)).numer
    def supported(p):
        while not p.is_ground:
            common = p.gcd(good)
            assert not common.is_ground, p
            p = p.exquo(common)
        return bool(p)
    def invertible(f):
        assert f and supported(f.numer) and supported(f.denom)
        return f
    names = [A, B, l, c, e, *phases[4:]]
    parent, *variables = ring(names,base)
    aa,bb,ll,cc,ee,*vv = variables
    rows, words = parent_data("y")
    rows = {k: parent.from_expr(f) for k,f in rows.items()}
    words = {k: parent.from_expr(f) for k,f in words.items()}
    def update(changes):
        for data in (rows,words):
            for k,f in data.items():
                data[k] = f.compose(changes)
    def unit(f):
        assert f.is_ground
        return invertible(f.LC)
    def pivot(name, x):
        f = rows[name]
        coef = unit(f.diff(x))
        value = x - f.quo_ground(coef)
        update([(x,value)])
        return value
    for n,key in ((6,"wxz"),(9,"wyz"),(8,"zwx"),(4,"wwx"),(5,"zxz"),(7,"wxy"),(10,"wxx")):
        pivot(key,vv[n-4])
    i = base.from_expr(sp.I)
    assert pivot("zyw",ee)==parent.ground_new(-i*(r*r-1)/(r*r+1))
    f,g = rows["zxw"],rows["wyy"]
    a,b,d,k = [x.LC if x.is_ground else None for x in (f.diff(cc),f.diff(ll),g.diff(cc),g.diff(ll))]
    det = invertible(a*k-b*d)
    z = [(cc,parent.zero),(ll,parent.zero)]
    m,n = -f.compose(z),-g.compose(z)
    cval,lval=(m*k-b*n).quo_ground(det),(a*n-m*d).quo_ground(det)
    assert cval==parent.ground_new(-i*(r**2+(-3+3*i)*r-i)/(3*(r+1)*(r+i)))
    assert lval==parent.ground_new(i*(r**2+(3-3*i)*r-i)/(3*(r+1)*(r+i)))
    update([(cc,cval),(ll,lval)])
    assert pivot("zxx",bb)==parent.ground_new(-4*(r**4-8*i*r**2-1)/(3*(r+1)**2*(r+i)**2))
    assert not any(rows.values())
    # Work with a common polynomial multiplier of all word coefficients.
    Q,r0,alpha,phi = ring("r,A,v11",sp.QQ_I)
    den = base.ring.one
    for f in words.values():
        for a in f.values():
            den = den.lcm(a.denom)
    assert supported(den)
    def encode(f):
        args={}
        for monomial, a in f.items():
            assert not any(monomial[1:-1])
            for (j,),coeff in (a.numer*den.exquo(a.denom)).items():
                args[j,monomial[0],monomial[-1]]=coeff
        return Q.from_dict(args)
    words={key:encode(f) for key,f in words.items()}
    frame=[(w,1 if j<6 else -1)for j,w in enumerate(("xx","xz","xw","yy","yz","zw","xy","xz","xw","yz","yw","zw"))]
    entries={(j,k):words[s+t]+b*words[s+t[::-1]]+a*words[s[::-1]+t]+a*b*words[s[::-1]+t[::-1]]
             for j,(s,a) in enumerate(frame) for k,(t,b) in enumerate(frame) if j<k}
    @cache
    def pf(L):
        if not L:return Q.one
        return sum(((-1)**(j+1)*entries[L[0],L[j]]*pf(L[1:j]+L[j+1:]) for j in range(1,len(L))),Q.zero)
    def coefficients(f):
        assert f and all(k+m<=1 for j,k,m in f)
        return [base.ring.from_dict({(j,):co for (j,k,m),co in f.items() if (k,m)==ab})
                for ab in ((1,0),(0,1),(0,0))]
    center=tuple(range(6))
    p=coefficients(pf(center))
    pairs=list(combinations(range(6,12),2))
    ff={j:coefficients(pf(center+pairs[j])) for j in (4,8,11)}
    gcd=base.ring.zero
    for j,k in ((8,11),(4,8)):
        a,b=ff[j],ff[k]
        d=a[0]*b[1]-a[1]*b[0]
        assert d*p[2]+(a[1]*b[2]-a[2]*b[1])*p[0]+(a[2]*b[0]-a[0]*b[2])*p[1]==0
        gcd=gcd.gcd(d)
    assert gcd and supported(gcd)


if __name__=="__main__":
    check()
    print("PASS every finite ordinary intersecting pair in horizontal direction y forces the principal Pfaffian to vanish")
