"""Exact two-stage elimination and six number fields on the additive first-form chart."""
from functools import reduce
from itertools import combinations
from flint import fmpq_poly
from first_I_additive_cayley_quartics import S,SO,SZ,s,H,k,d,equations,monic,parts,substitute

# In this module s,H,k are respectively y,v,z in the descended chart.

def gcds(polys):
    return reduce(lambda a,b:a.gcd(b),polys,SZ)


def inverse_mod(a,mod):
    def univariate(f):
        co=f.to_dict()
        assert all(not (m[0] or m[1] or m[3]) for m in co)
        return fmpq_poly([co.get((0,0,i,0),0) for i in range(f.degrees()[2]+1)])
    g,b,_=univariate(a).xgcd(univariate(mod))
    assert g==1
    return sum((v*k**i for i,v in enumerate(b)),SZ)


def gcd_in_field(polys,mod):
    def lead(f):
        return parts(f,0)[f.degrees()[0]]
    def normal(f):
        return (f*inverse_mod(lead(f),mod))%mod if f else f
    g=SZ
    for q in polys:
        f=normal(q%mod)
        while f:
            v=g
            while v and v.degrees()[0]>=f.degrees()[0]:
                v=(v-lead(v)*s**(v.degrees()[0]-f.degrees()[0])*f)%mod
            g,f=f,normal(v)
        if g==SO:
            break
    return g


def verify():
    q,extra=equations()
    assert len(q)==6 and len(extra)==4 and q[1].degrees()[1]==1
    b=q[1].derivative(1);c=q[1].subs({1:0})
    projected=[substitute(f,1,-c,b) for f in q if f!=q[1]]
    common=gcds(projected)
    curve,rem=divmod(monic(common),(s+1)*k**2)
    assert not rem and curve.degrees()[:3]==(6,0,13)
    outside=[f/common for f in projected]
    finite1=gcds(outside[0].resultant(f,0) for f in outside[1:])
    finite2=gcds(curve.resultant(substitute(f,1,-c,b)%curve,0) for f in extra[:2])
    assert finite1 and finite2
    fields={}
    for z in (finite1,finite2):
        for f,e in z.factor()[1]:
            f=monic(f)
            if f not in (k,k-1,k-2,k-4):
                assert not any(f.degrees()[i]>0 for i in (0,1,3))
                fields[str(f)]=f
    assert sorted(f.degrees()[2] for f in fields.values())==[1,2,7,7,8,12]
    for field in fields.values():
        native=[f%field for f in q]
        more=[f%field for f in extra]
        pairs=list(combinations(native,2))+[(a,b) for a in native[:3] for b in more]
        gy=gcd_in_field((a.resultant(b,1)%field for a,b in pairs),field)
        assert gy
        # In each of the six fields gy happens to have entirely rational coefficients.
        assert gy.degrees()[2]==0 and not (s*s-1)**max(gy.degrees()[0],1)%gy
    print('PASS full ordinary additive chart outside s,H=-1 and sH=1: six original quartic rank minors, one Veronese relation, exact Cayley descent, and six terminal characteristic-zero fields.')


if __name__=='__main__':
    verify()
