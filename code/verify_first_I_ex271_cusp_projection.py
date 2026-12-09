"""Prove finite original (s,r) support on the torus curve s^2+r^3=0."""
import hashlib
import resource
import signal

from flint import fmpq, nmod_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import archive
from verify_first_I_qplus_gdim269_sr_projection import (
    BASE, KV, MOD, PINS, ROOT, SETS, determinant,
)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest() == PINS[BASE]
    raw = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    source = raw['actual_original_physical_closed_Q']
    ring = nmod_mpoly_ctx.get(('n','ell'),MOD)
    n, ell = ring.gens()
    t = 2
    s, r = t**3, -t**2
    assert s*s+r**3 == 0
    matrix = []
    for row in source:
        values = []
        for entry in row:
            assert not entry['imag'] and entry['den'] == [[[0,0,0,0,0],'1']]
            d = {}
            for (i,j,h,u,e),c in entry['real']:
                q = fmpq(c)
                z = int(q.p)*pow(int(q.q),-1,MOD)*s**j*r**h*KV**e
                d[i,u] = (d.get((i,u),0)+z)%MOD
            values.append(ring.from_dict(d))
        matrix.append(values)
    J = ell**2+(r+1)*(n-3)*ell+r*n**2-(r*r+4*r+1)*n+3*(r*r+r+1)
    forms = []
    for idx in (1,0,2):
        q,rem = divmod(determinant([matrix[i] for i in SETS[idx]],ring),ell**2*J**2)
        assert not rem
        forms.append(q)
    assert [f.degrees()[1] for f in forms] == [8,8,11]
    x = nmod_poly([0,1],MOD)
    A = (1+r+pow(r,-1,MOD))%MOD
    B = (1+s*pow(r,-1,MOD)+r*pow(s,-1,MOD))%MOD
    beta = -(s-r)*(s-r*r)*pow(s*r,-1,MOD)%MOD
    result = []
    for f in forms[1:]:
        z = forms[0].resultant(f,1)
        terms = z.to_dict()
        assert all(j==0 for i,j in terms)
        y = nmod_poly([int(terms.get((i,0),0)) for i in range(z.degrees()[0]+1)],MOD)
        h,rem = divmod(y,(x-A)**4*(x-B)**4)
        assert not rem
        result.append(h)
    p,q = result
    assert (p.degree(),q.degree())==(56,88)
    core = int(p.resultant(q))*pow(int(p.leading_coefficient()),96-q.degree(),MOD)%MOD
    edges = []
    for n0,ell0 in ((A,0),(B,beta)):
        residual = []
        for f in forms[:2]:
            terms = f.subs({'n':n0}).to_dict()
            w = nmod_poly([int(terms.get((0,j),0)) for j in range(9)],MOD)
            h,rem = divmod(w,(x-ell0)**2)
            assert not rem and h.degree()==6
            residual.append(h)
        edges.append(int(residual[0].resultant(residual[1])))
    assert (core,edges)==(25439,[13141,39815])
    print('PASS finite (s,r) projection on s^2+r^3=0 for all n; three residues',core,*edges)


if __name__=='__main__':
    main()
