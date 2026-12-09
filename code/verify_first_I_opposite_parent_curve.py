"""Confine all opposite-ratio first-form AS projection parameters to a curve."""
import gzip
import hashlib
import json
from functools import cache, reduce
from math import prod
from pathlib import Path

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat
import verify_first_I_gdim307_positive_distinct_roots_empty as joint
from verify_first_I_opposite_parent_sextic import coefficient_rows
from verify_first_I_gdim306_positive_moving_parent import DATA, ORIGINAL, TWELVE

BASE = joint.B
h,p,u = BASE.gens()
one,zero = BASE.constant(1),BASE.constant(0)
RING = fmpq_mpoly_ctx.get(('h','p','u','b','v1','v4','v5','v6','v7'))
H,P,U,*phase = RING.gens()
ONE,ZERO = RING.constant(1),RING.constant(0)
UNITS = [h,u,u-1,u+1]
CERT = Path(__file__).resolve().parents[1]/'certificates/first_I_opposite_parent_conic_surface.json.gz'


def lift(q):
    return RING.from_dict({exp+(0,)*6:a for exp,a in q.to_dict().items()})


def primitive(poly,units):
    for gate in units:
        while poly and not poly%gate:
            poly //= gate
    return poly/poly.leading_coefficient() if poly else poly


def marked_phase(scaled):
    # Here h is a root of the original cubic and p=h-y.
    _,pivots = coefficient_rows()
    source = joint.first
    frame = joint.backsolve(pivots,[12,1,4,5,6,7],source.ZERO,source.ONE)[:12]
    x = (1-h*h*p,h)
    y = (h-p,one)
    position = [(h*u,one),(-u*u*h**3-1,h*u)] if scaled else [(h,u),(h*p,u)]
    coeffs = joint.strip(joint.substitute(sum(frame,[]),[x,y,(u,one)]+position),UNITS)
    theta = [sum((lift(q)*z for q,z in zip(coeffs[i:i+6],phase)),ZERO) for i in range(0,len(coeffs),6)]
    return theta,[x,y,(u*u+1,u)]


def main_pfaffian(theta,params):
    source = json.loads(DATA.read_text())['global_kernel_numerator']
    coefficients = joint.substitute([fmpq_mpoly(q,ORIGINAL) for row in source for q in row],params)
    mat = {pair:sum((lift(c)*v for c,v in zip(coefficients[i*12:(i+1)*12],theta)),ZERO)
           for i,pair in enumerate(TWELVE) if pair[1]<6}
    @cache
    def pf(indices):
        if not indices:
            return ONE
        return sum(((-1)**(j+1)*mat[indices[0],indices[j]]*pf(indices[1:j]+indices[j+1:])
                    for j in range(1,len(indices))),ZERO)
    return primitive(pf(tuple(range(6))),[lift(g) for g in UNITS])


def original_quadrics(theta,params):
    assert hashlib.sha256(joint.QFILE.read_bytes()).hexdigest() == '5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    source = json.loads(joint.QFILE.read_text())
    inputs = source['known_six_quadrics']+[a['quadric'] for a in source['records']]+[source['reflected_quadric']]
    ring = fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    units = [lift(g) for g in UNITS]
    rows = []
    for line in inputs:
        poly = fmpq_mpoly(line,ring)
        degrees = poly.degrees()[12:]
        row = ZERO
        for exp,c in poly.to_dict().items():
            factor = prod(a**i*b**(d-i) for (a,b),i,d in zip(params,exp[12:],degrees))
            row += lift(c*factor)*prod(f**j for f,j in zip(theta,exp[:12]) if j)
        rows.append(primitive(row,units))
    assert len(rows)==15
    return rows


def conic(g,a,s):
    return ((g*g-g*a-g)*s**3+(-3*g*g+a*a-5*g+a)*s*s
            +(-g*a-a*a+5*g+3)*s+g+a-1)


def check_quadratic_identity(rows,main):
    gate = H**3*U**4+H**2*P*U**2+1
    target,rem = divmod(main,phase[0]*gate)
    assert not rem and target
    assert hashlib.sha256(CERT.read_bytes()).hexdigest() == '5c0a605f0e54188d7f8e7b6057115aa11e913c17b7d2d107a9e82e0cc3d8e0b2'
    data = json.loads(gzip.decompress(CERT.read_bytes()))
    def decode(terms):
        return lift(BASE.from_dict({(i,j,k):fmpq(v) for i,j,k,v in terms}))
    den = decode(data['denominator'])
    assert len(data['weights'])==15
    assert den*target == sum((decode(w)*q for w,q in zip(data['weights'],rows)),ZERO)
    assert primitive(den,[lift(g) for g in UNITS]+[gate]) == conic(H**3,H**2*P,U**2)
    return target


def descend(q):
    # Divide out a common Laurent monomial after p=a/h² and a diagonal phase change.
    powers_h = (0,2,0,1,1,0)
    powers_u = (0,1,1,0,1,0)
    terms = []
    for (i,j,k,*m),c in q.to_dict().items():
        ie = i-2*j+sum(v*w for v,w in zip(m,powers_h))
        ke = k+sum(v*w for v,w in zip(m,powers_u))
        terms.append(((ie,j,ke,*m),c))
    m_h = min(e[0] for e,c in terms)
    m_u = min(e[2] for e,c in terms)
    assert all((e[0]-m_h)%3 == (e[2]-m_u)%2 == 0 for e,c in terms)
    return RING.from_dict({((e[0]-m_h)//3,e[1],(e[2]-m_u)//2,*e[3:]):c for e,c in terms})


SELECTED = list(range(0,90,6))+[1,2,3,7,8,9,10,13,14,15,16,19,20,21,22,23,61,62,63,64,65,74,75,76,77,80,81,82,83]


def coefficient_matrix(columns):
    def split(poly):
        result = {}
        for exp,c in poly.to_dict().items():
            result.setdefault(exp[3:],{})[exp[:3]]=c
        return {m:BASE.from_dict(d) for m,d in result.items()}
    parts = [split(col) for col in columns]
    mon = sorted(set().union(*(set(d) for d in parts)))
    return [[d.get(m,zero) for d in parts] for m in mon]


def rank_test(rows):
    columns = [z*q for q in map(descend,rows) for z in phase]
    matrix = coefficient_matrix([columns[i] for i in SELECTED])
    def normalize(row):
        nonzero = [q for q in row if q]
        if not nonzero:
            return row
        factor = reduce(lambda a,b:a.gcd(b),nonzero)*nonzero[0].leading_coefficient()
        return [q/factor for q in row]

    pt = (-1,fmpq(-10,3),4)
    prime = 1009
    def residue(q):
        val = q(*pt)
        return int(val.p)*pow(int(val.q),-1,prime)%prime
    mod = nmod_mat([[residue(q) for q in row] for row in matrix],prime)
    echelon,rank = mod.rref()
    assert rank==43
    pivots = [next(i for i in range(mod.ncols()) if echelon[j,i]) for j in range(rank)]
    rest = next(i for i in range(mod.ncols()) if i not in pivots)
    pending = [normalize([row[i] for i in pivots]+[row[rest]]) for row in matrix]
    active = list(range(rank))
    while active:
        options = [(len(row[j]),sum(map(bool,row))*sum(bool(t[j]) for t in pending),
                    row[j].total_degree(),sum(map(len,row)),i,j)
                   for i,row in enumerate(pending) for j in active if row[j]]
        *_,i,j = min(options)
        pivot = pending.pop(i)
        active.remove(j)
        for i,row in enumerate(pending):
            if row[j]:
                common = pivot[j].gcd(row[j])
                a,b = pivot[j]//common,row[j]//common
                assert a.total_degree()+max(q.total_degree() for q in row)<=95
                pending[i] = normalize([a*v-b*w for v,w in zip(row,pivot)])
    assert not any(any(row) for row in pending)
    assert conic(*pt)==0
    # Nondegeneracy at s=4 proves generic geometric irreducibility; exclude vertical content.
    F = conic(h,p,u)
    blocks = {}
    for (i,j,k),c in F.to_dict().items():
        blocks.setdefault((i,j),{})[0,0,k]=c
    assert reduce(lambda a,b:a.gcd(b),map(BASE.from_dict,blocks.values())).is_constant()
    specialized = F.subs({'u':4})
    m = specialized.to_dict()
    entry = lambda i,j:m.get((i,j,0),0)
    a,b,c,d,e,f = [entry(i,j) for i,j in ((2,0),(1,1),(0,2),(1,0),(0,1),(0,0))]
    assert 4*a*c*f+b*d*e-a*e*e-c*d*d-b*b*f != 0


def main():
    assert not main_pfaffian(*marked_phase(False))
    theta,params = marked_phase(True)
    original = original_quadrics(theta,params)
    check_quadratic_identity(original,main_pfaffian(theta,params))
    rank_test(original)
    print('PASS. All first-form projections with a negative intrinsic parent have dimension at most one, on a proper determinantal subset of an explicit rational conic surface.')


if __name__=='__main__':
    main()
