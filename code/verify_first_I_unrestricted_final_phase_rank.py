"""Certify rank three of the last-phase coefficient matrix on every allowed parent."""
import gzip
import hashlib
import json
import resource
import signal
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_diagonal_global_beta_unit_Q_P import CERT

ROOT = Path(__file__).resolve().parents[1]
PIN = 'edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b'
RING = fmpq_mpoly_ctx.get(('n','u','A','C','k'))
n,u,A,C,k = RING.gens()
qplus = k**2+2*k-1
r = u*A
site_a = n*r-r*r-r-1
site_b = n*r-u*u-r-A*A
E = n*A*(u-A)+(u*u-1)*A*C+u*A**3-1
V = k*u*E+(u*u-1)*(u*A*C+A**3+u)
BASE_UNITS = (A,u,u-1,u+1,u*u+1,k-1,k+1)


def strip(polynomial,gates):
    assert polynomial
    for gate in gates:
        while not polynomial%gate:
            polynomial //= gate
    return polynomial/polynomial.leading_coefficient()


def specialize(poly,index,num,den):
    if not poly:
        return poly
    degree = int(poly.degrees()[index])
    parts = [{} for _ in range(degree+1)]
    for m,c in poly.to_dict().items():
        e = m[index]
        parts[e][m[:index]+(0,)+m[index+1:]] = c
    return sum((RING.from_dict(d)*num**j*den**(degree-j) for j,d in enumerate(parts) if d),
               RING.constant(0))


def along(poly,gate):
    denominator = gate.derivative(3)
    numerator = -gate.subs({'C':0})
    assert gate==denominator*C-numerator and strip(denominator,BASE_UNITS).is_one()
    return specialize(poly,3,numerator,denominator)


def source():
    raw = (ROOT/CERT).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PIN
    data = json.loads(gzip.decompress(raw))
    gamma = data['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']
    gamma = [fmpq_mpoly(t,RING) for t in gamma['actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b']]
    rows = data['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
    leading = []
    terms = ((1,0,1,0),(0,1,1,0),(0,0,1,1))
    for j,row in enumerate(rows):
        assert row['owner']==j and row['x2_degree_at_most_one']
        values = {tuple(m):fmpq_mpoly(z,RING) for m,z in row['actual_x0_x1_x2_b_quadric'] if m[2]}
        assert set(values)<=set(terms)
        leading.append([values.get(m,RING.constant(0)) for m in terms])
    assert len(leading)==15
    return gamma,leading


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    gamma,L = source()
    w = (u-A)*(r-1)**2*site_b*site_a**2
    assert gamma[2]==-qplus*(k*k-1)*A*u*(u*u+1)*(u*u-1)**2*E**2
    closed = [along(q,E) for q in gamma]
    assert all(not q%w for q in closed)
    assert closed[0]==-(k*k-1)*qplus*(u*u+1)*A**2*(u*u-1)**3*w
    pivot = L[10]
    assert strip(pivot[0],BASE_UNITS).is_one()
    H = {}
    for i in (0,1,2,3,5):
        a,b,c = L[i]
        h,j = pivot[0]*b-a*pivot[1],pivot[0]*c-a*pivot[2]
        content = h.gcd(j)
        assert strip(content,BASE_UNITS).is_one()
        H[i] = h//content,j//content
    def minor(i,j):
        return H[i][0]*H[j][1]-H[i][1]*H[j][0]
    assert strip(minor(2,5),BASE_UNITS+(qplus,E,V)).is_one()
    assert strip(along(minor(0,1),E),BASE_UNITS+(u-A,r-1,site_b,site_a)).is_one()
    assert strip(along(E,V),BASE_UNITS+(u-A,site_b)).is_one()
    P,Q = [strip(along(minor(0,j),V),BASE_UNITS+(qplus,u-A,site_b)) for j in (1,3)]
    assert P.degrees()[0]==Q.degrees()[0]==1
    resultant = P.resultant(Q,0)
    assert strip(resultant,BASE_UNITS+(qplus,u-A,A-1,A+1,r-1)).is_one()
    # The exceptional factors of this n-resultant are exhausted without a division by them.
    for sign in (1,-1):
        d = (u-sign)*(sign*n*u-u*u-sign*u-1)
        f = P.subs({'A':sign})
        g = 2*Q.subs({'A':sign})
        assert f==d*(u*u*(k*k-1)-sign*u*(k+1)**3-2*k)
        assert g==d*(2*u*u*k+sign*u*(k+1)**3-k*k+1)
        assert f+g==d*(u*u-1)*qplus
    d = (u*u-1)*(n*u*u-u**4-u*u-1)
    f,g = [specialize(poly,2,RING.constant(1),u) for poly in (P,2*Q)]
    assert f==d*(u*u*(k*k-1)-2*k) and g==d*(2*u*u*k-k*k+1)
    assert f+g==d*(u*u-1)*qplus
    print('PASS unrestricted original last-phase rank 3; Pfaffian coordinates and both closed base branches certified')


if __name__=='__main__':
    verify()
