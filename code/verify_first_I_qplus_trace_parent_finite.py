"""Two coprime projected equations on the parent trace n=1+s/r+r/s."""
import hashlib
import resource
import signal

from flint import fmpz_mpoly, fmpz_mpoly_ctx, nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_trace_parent_source import CERT
from verify_first_I_qplus_gdim269_sr_projection import max_assignment


def assignment(rows, index):
    w = []
    for pair in rows:
        deg = {}
        for f in pair:
            for m in f.to_dict():
                deg[m[2]] = max(m[index],deg.get(m[2],-1))
        w.append([deg[i] for i in range(len(deg))])
    a,b = w
    weights = [[-1000]*j+a+[-1000]*(len(b)-2-j) for j in range(len(b)-1)]
    weights += [[-1000]*j+b+[-1000]*(len(a)-2-j) for j in range(len(a)-1)]
    return max_assignment(weights)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert hashlib.sha256((ROOT/CERT).read_bytes()).hexdigest()=='e75975a9d0de322d6f28b7b2eec8b5150cdea1e1d196221372a49eaf5a988367'
    ring = fmpz_mpoly_ctx.get(('s','r','w'))
    s,r,w = ring.gens()
    rows = [[fmpz_mpoly(z,ring) for z in pair] for pair in archive(CERT)['primitive_forms']]
    U = s*(r-1)*(s-r*r)
    for pair in rows:
        for f in pair:
            d = f.to_dict()
            f0 = ring.from_dict({m:z for m,z in d.items() if m[2]==0})
            f1 = ring.from_dict({m:z for m,z in d.items() if m[2]==1})
            assert not f0%U**3 and not f1%U
            assert not f.compose(0*s,r,r**3,ctx=ring)
            highest = max(j+3*h for i,j,h in d)
            top = ring.from_dict({m:z for m,z in d.items() if m[1]+3*m[2]==highest})
            assert not top.compose(s,1+0*r,1+0*w,ctx=ring)
    assert [[assignment([rows[0],g],i) for g in rows[1:]] for i in (0,1)]==[[132,208],[108,174]]
    p,kval = 65537,4079
    ctx = nmod_mpoly_ctx.get(('x','w'),p)
    X,W = ctx.gens()
    x = nmod_poly([0,1],p)
    for var,other in ((0,13),(1,11)):
        ss,rr = (x,other) if var==0 else (other,x)
        gate = ss**6*(rr-1)**5*(ss-rr**2)**5
        forms = []
        for pair in rows:
            out = ctx.constant(0)
            for k,g in enumerate(pair):
                ds = {}
                for m,z in g.to_dict().items():
                    key = m[var],m[2]
                    ds[key] = (ds.get(key,0)+int(z)*pow(other,m[1-var],p)*kval**k)%p
                out += ctx.from_dict(ds)
            forms.append(out)
        assert [f.degrees()[1] for f in forms]==[6,6,9]
        polys = []
        for f in forms[1:]:
            h = forms[0].resultant(f,1)
            ds = h.to_dict()
            projected = nmod_poly([int(ds.get((j,0),0)) for j in range(h.degrees()[0]+1)],p)
            residual,rem = divmod(projected,gate)
            assert not rem
            polys.append(residual)
        f,g = polys
        assert (f.degree(),g.degree())==[(121,197),(92,158)][var]
        assert f.gcd(g).degree()==0
        print(f'PASS trace parent projection {var}: coprime exact-degree reductions {f.degree()},{g.degree()}; resultant {int(f.resultant(g))}')


if __name__=='__main__':
    main()
