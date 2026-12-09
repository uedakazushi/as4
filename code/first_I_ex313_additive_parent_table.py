"""Eight original equations as an 8 x 3 coefficient matrix on the ordinary additive chart."""
from functools import cache,reduce
from itertools import combinations
from math import prod
from flint import fmpq_mpoly_ctx
import first_I_ex311_ordinary_joint as old

S=fmpq_mpoly_ctx.get(('s','H','k','d'))
s,H,k,d=S.gens();SZ=S.constant(0);SO=S.constant(1)
SUNITS=(s,H,k,d,s-1,H-1,k-1,k+1,k-2,k-3)

def primitive(f,units):
    for v in units:
        while f and not f%v:f//=v
    return f/f.leading_coefficient() if f else f


@cache
def line_data():
    x,y,u,A,C,k0,a,c,w,d0=old.R.gens()
    unit=old.UNITS+(k0-2,k0-3)
    residual,_=old.joint_phases()
    def shift(f):return old.normalize(f.compose(x,y,u,A,C,k0,a,c,2-k0,d0),unit)
    mat=[old.linear(shift(residual[i])) for i in (10,15,19)]
    tangent=[(-1)**i*old.determinant([r[:i]+r[i+1:4] for r in mat]) for i in range(4)]
    content=reduce(lambda a,b:a.gcd(b),tangent)
    assert old.normalize(content,unit)==old.O
    tangent=[z/content for z in tangent]
    return residual,tangent,shift


@cache
def table():
    x,y,u,A,C,k0,a,c,w,d0=old.R.gens()
    unit=old.UNITS+(k0-2,k0-3)
    residual,tangent,shift=line_data()
    V=[u*u*A+u*A*A*a*a+a, u*u*A*A*a+u+A*a*a, -u*A-A*A*a*a, -u*u*A*A*a*a-u*a, u*A*a]
    graph=[z+v*w for z,v in zip(V,tangent)]
    def on_line(f):
        groups={}
        for mon,co in f.to_dict().items():
            m=list(mon);part=tuple(m[i] for i in old.AXES)
            for i in old.AXES:m[i]=0
            groups.setdefault(part,{})[tuple(m)]=co
        degree=max(map(sum,groups))
        return sum((old.R.from_dict(co)*V[4]**(degree-sum(ex))*prod(z**e for z,e in zip(graph,ex) if e)
                    for ex,co in groups.items()),old.Z)
    out=[]
    for f in [residual[14],residual[21]]+[old.quadric(i) for i in range(6)]:
        pol=on_line(shift(f));assert pol and not pol%w
        pol=old.normalize(pol,unit+(w,));bag=[]
        for mon,coeff in pol.to_dict().items():
            xx,yy,ue,ae,cc,kk,he,ccc,ww,de=mon
            assert not (xx or yy or cc or ccc) and ww in (0,1)
            at=ae+he-2*ww
            bag.append((ue-ww-at,at,he,kk,de,ww,coeff))
        umin=min(r[0] for r in bag); amin=min(r[1] for r in bag)
        pieces=[{} for _ in range(3)]
        for ue,at,he,kk,de,ww,coeff in bag:
            assert (ue-umin)%2==0 and at-amin in (0,3) and not (ww and at>amin)
            col=0 if ww else 1 if at>amin else 2
            pieces[col][((ue-umin)//2,he,kk,de)]=coeff
        out.append([S.from_dict(p) for p in pieces])
    return out


def det3(rows):
    (a,b,c),(d,e,f),(g,h,i)=rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


@cache
def minors():
    return [primitive(f,SUNITS+(s-H,)) for rows in combinations(table(),3) if (f:=det3(rows))]
