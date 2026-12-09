"""A single negative exceptional intrinsic ratio is impossible on the main U111 chart."""
from functools import cache

from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_positive_phase_graph import base, primitive


def verify():
    ring = fmpq_mpoly_ctx.get(('x','y','a','h','u','v','w','f','g'))
    x,y,a,h,*phase = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    C = base.matrix()
    def contracted(matrix, lift, slope, last, den):
        frame = [sum((lift(q)*v for q,v in zip(col,(den,den*slope,last))),z)
                 for col in zip(*(base.word(2,j) for j in (0,1,3)))]
        return [[sum((q*b for q,b in zip(col,frame)),z) for col in zip(*row)] for row in matrix]
    native = [[[q.compose(x,y) for q in col] for col in row] for row in C]
    rows = contracted(native,lambda q:q.compose(x,y),a,h,o)
    unknown = (0,1,2,4,6,7,8,9,11)
    rows = {i:primitive([r[j]+r[3]*v for j,v in zip(unknown,(0,0,0,0,0,-2,x,0,-y))]+[
            r[10]-a*r[5]+r[3]*(-x*a-y-2*h)],()) for i,r in enumerate(rows)}
    pivots = []
    for i,j in ((0,2),(2,0),(4,3),(10,4)):
        pivot = rows.pop(i)
        assert pivot[j] and pivot[j].is_constant()
        pivots.append((j,pivot))
        for label,r in rows.items():
            if r[j]:
                rows[label] = primitive([pivot[j]*f-r[j]*g for f,g in zip(r,pivot)],())
    F,G = x+y*a*a+y*h+a*a*h-2*a+h*h,x*a*a-y*a-a**3+1
    assert [(i,r) for i,r in rows.items() if any(r)]==[(6,primitive([z]*9+[F],())),(8,primitive([z]*9+[G],()))]
    # Hereafter x denotes c, with original coefficients (a^2-c)/a and (1-ac)/a.
    c = x
    X,Y = a*a-c,1-a*c
    assert a*(a+h*h+a*a*h-2*a)+(X-a*a)+(a*a+h)*Y == (h-c)*(a**3+a*h+1)
    def lift(f,hn,hd):
        dx,dy,_,dh,*_ = [max(0,i) for i in f.degrees()]
        return sum((t*X**i*Y**j*a**(dx+dy-i-j+l)*hn**m*hd**(dh-m)
                    for (i,j,l,m,*_),t in f.to_dict().items()),z),a**(dx+dy)*hd**dh
    for second,(hn,hd) in enumerate(((c,o),(-a**3-1,a))):
        vals = {j:v for j,v in zip((1,5,6,7,8),phase)}
        vals[9] = o
        for j,row in reversed(pivots):
            row = [lift(q,hn,hd) for q in row]
            common = max((d for n,d in row),key=lambda d:d.degrees()[2])
            r = [q*(common/d) for q,d in row]
            num = -sum((v*r[l] for l,v in vals.items()),z)
            den = r[j]
            gcd = num.gcd(den)
            vals = {l:v*(den/gcd) for l,v in vals.items()}
            vals[j] = num/gcd
        scale = vals[9]*a*hd
        v = {unknown[j]:q*a*hd for j,q in vals.items() if j!=9}
        v[5],v[10] = -a*scale,scale
        v[3] = (X*(v[5]+v[8])-Y*(v[10]+v[11]))/a-2*v[7]-2*hn*(scale/hd)
        def coeff(f):
            return sum((p*X**i*Y**j*a**(2-i-j) for (i,j),p in f.to_dict().items()),z)
        m = [[sum((coeff(q)*v[j] for j,q in enumerate(col)),z) for col in row] for row in C]
        @cache
        def pf(ids):
            if not ids:
                return o
            return sum(((-1)**(j+1)*m[ids[0]][k]*pf(ids[1:j]+ids[j+1:])
                        for j,k in enumerate(ids[1:],1)),z)
        ss = tuple(range(6))
        P = pf(ss)
        if second:
            assert P and pf(ss+(9,11))==-2*a*a*scale*P
        else:
            assert not P
    print('PASS: a single negative intrinsic ratio is impossible on every main U111 projection.')


if __name__=='__main__':
    verify()
