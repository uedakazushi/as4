"""Bound all n,ell fibres over s^2+r^3=0 using the two actual monic-cover minors."""
from hashlib import sha256
from math import comb, lcm, prod
import resource
import signal

from flint import fmpq, fmpz_poly, nmod_mat
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_ex269_rminus_plane import determinant, check_direction
from verify_first_I_qplus_gdim269_sr_projection import BASE, KV, MOD, PINS, SETS, max_assignment


def source_matrix(physical,n):
    owners = list(dict.fromkeys(SETS[0]+SETS[1]))
    indices = [[owners.index(i) for i in family] for family in SETS[:2]]
    matrix, tau_degrees, ell_degrees = [], [], []
    for owner in owners:
        row = physical[owner]
        scale = lcm(*(int(fmpq(c).q) for entry in row for m,c in entry['real']))
        values, dt, dl = [], [], []
        for entry in row:
            assert not entry['imag'] and entry['den'] == [[[0,0,0,0,0],'1']]
            terms = {}
            for (a,b,r,e,k),co in entry['real']:
                assert e<=3 and k<=1
                h = 3*b+2*r
                d = terms.setdefault((e,k),{})
                d[h] = d.get(h,0) + int(fmpq(co)*scale)*n**a*(-1)**r
            val = {m:fmpz_poly([d.get(i,0) for i in range(max(d)+1)]) for m,d in terms.items()}
            assert max(f.degree() for f in val.values())<=100
            values.append(val)
            dt.append(max(f.degree() for f in val.values()))
            dl.append(max(e for e,k in val))
        matrix.append(values)
        tau_degrees.append(dt)
        ell_degrees.append(dl)
    for family in indices:
        assert max_assignment([tau_degrees[i] for i in family]) == 240
        assert max_assignment([ell_degrees[i] for i in family]) == 14
    return matrix,indices


def gate(t,powers):
    factors = t,t-1,t+1,t*t+1,t*t-t+1,t*t+t+1
    return prod(f**e for f,e in zip(factors,powers,strict=True))


def grid(physical,n):
    matrix,indices = source_matrix(physical,n)
    result=[[],[]]
    for t in range(3,244):
        r = -t*t
        unit = gate(t,(58,30,8,0,8,30))
        fixed = [[[[int(p(t)) if (p:=entry.get((i,k))) else 0 for i in range(4)]
                   for k in range(2)] for entry in row] for row in matrix]
        lines = [[],[]]
        for ell in range(31,46):
            ell2,ell3 = ell**2,ell**3
            image = [[tuple(a+b*ell+c*ell2+d*ell3 for a,b,c,d in entry)
                      for entry in row] for row in fixed]
            J = ell2+(r+1)*(n-3)*ell+r*n*n-(r*r+4*r+1)*n+3*(r*r+r+1)
            divisor = unit*ell2*J**2
            assert divisor
            for i,family in enumerate(indices):
                x,y = determinant([image[j] for j in family])
                u,rem = divmod(x,divisor)
                v,rem1 = divmod(y,divisor)
                assert not rem and not rem1 and max(abs(x).bit_length(),abs(y).bit_length())<40000
                lines[i].append((u,v))
        for i,line in enumerate(lines):
            check_direction(line,8)
            result[i].append(line[:9])
    for tab in result:
        for col in zip(*tab):
            check_direction(col,40)
    return [tab[:41] for tab in result]


def lagrange(nodes):
    # The common nonzero scaling is (len(nodes)-1)!.
    x = fmpz_poly([0,1])
    weights=[]
    for j,t in enumerate(nodes):
        w=prod((x-u for u in nodes if u!=t),start=fmpz_poly([1]))
        w*=(-1)**(len(nodes)-j-1)*comb(len(nodes)-1,j)
        weights.append(w)
    return weights


def differences(values):
    leading=[]
    while values:
        leading.append(values[0])
        values=[tuple(b-a for a,b in zip(x,y)) for x,y in zip(values,values[1:])]
    return leading


def section_resultants(g):
    ell_weights = lagrange(range(31,40))
    field_weights = [w%fmpz_poly([-1,2,1]) for w in lagrange(range(17))]
    families=[]
    for tab in g:
        values=[]
        for row in tab:
            values.append(tuple(sum(row[j][k]*int(ell_weights[j][i]) for j in range(9))
                                for k in (0,1) for i in range(9)))
        families.append(differences(values))
    quotients=[]
    for t in range(3,701):
        A,B = [[(d[0][i],d[0][9+i]) for i in range(9)] for d in families]
        for d in families:
            for j in range(len(d)-1):
                d[j]=tuple(x+y for x,y in zip(d[j],d[j+1]))
        c0,c1=0,0
        for z,w in enumerate(field_weights):
            a=fmpz_poly([x+z*y for x,y in A])
            b=fmpz_poly([x+z*y for x,y in B])
            assert a.degree()==b.degree()==8
            val=int(a.resultant(b))
            c0+=val*int(w[0])
            c1+=val*int(w[1])
        assert max(abs(c0).bit_length(),abs(c1).bit_length())<40000
        divisor=gate(t,(64,6,7,4,1,6))
        z0,rem0=divmod(c0,divisor)
        z1,rem1=divmod(c1,divisor)
        assert not rem0 and not rem1
        quotients.append((z0,z1))
    check_direction(quotients,349)
    return [(c0+KV*c1)%MOD for c0,c1 in quotients]


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    src=archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    values=[section_resultants(grid(src['actual_original_physical_closed_Q'],n)) for n in (7,17)]
    rows=[]
    for t,pair in enumerate(zip(*values),3):
        row=[]
        for val in pair:
            for _ in range(349):
                row.append(val)
                val=val*t%MOD
        rows.append(row)
    assert len(rows)==698 and nmod_mat(rows,MOD).rank()==698
    print('PASS all s^2+r^3=0 fibres finite; two actual n-slice equations, rank 698')


if __name__=='__main__':
    main()
