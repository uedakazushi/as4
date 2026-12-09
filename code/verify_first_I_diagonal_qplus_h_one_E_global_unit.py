#!/usr/bin/env python3
"""All-parent E=0 exclusion from the fifteen actual normalized phase rows."""
import argparse
import hashlib
import itertools
import resource
import signal
import time

from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as BASE

CERT = 'certificates/first_I_diagonal_qplus_h_one_E_global_unit.json.gz'


def compute():
    start = time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    signal.alarm(120)
    previous = archive(BASE)
    src = previous['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    assert src['all_general_actual_J_difference_coefficients_and_closed_b_n_necessity_exact']
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    J = general_units(c)
    M = n*r-r*r-r-1
    N1 = n*s*r-r*r-r*s-s*s
    S = s+1
    dn, nn = r*(s-1), (r-s)*M
    E = (s-r)*M + dn*l
    assert str(a.bound(E)) == src['actual_E']
    H = (s-r)*(s-r*r)+s*r*l
    a.units = [n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,M,N1]
    mul = a.pmul
    cc = lambda G,i,d: coefficient(a, G, i, d)

    def subst(G, var, value):
        out = a.z
        for i in range(int(G.degrees()[var]), -1, -1):
            out = c.red(a.bound(mul(out, value) + cc(G,var,i)))
        return out

    def ell(G):
        if not G:
            return a.Z
        degree = int(G.degrees()[3])
        out = a.z
        for j in range(degree+1):
            out = a.bound(out + mul(cc(G,3,j), mul(nn**j, dn**(degree-j))))
        return a.norm(out, dn**degree)

    assert ell(E) == a.Z
    assert ell(J) == a.norm((r-1)**2*M*N1, dn**2)
    assert ell(H) == a.norm(-(s-r)*N1, s-1)
    assert a.unit(dn) and a.unit(nn)
    coeffs = {tuple(m):a.decode(v) for m,v in zip(src['actual_reference_difference_phase_monomials'],
                                                   src['actual_reference_difference_coefficients'])}
    special = {}
    for mon,(N,D) in coeffs.items():
        special[mon] = c.mul(ell(N), c.inv(ell(D)))
    const = (k-1)*r*S*M*(r-1)
    assert special[(0,0,0)] == a.poly(S*const)
    assert special[(0,0,1)] == a.poly(-const/2)
    assert all(value == a.Z for m,value in special.items() if m not in [(0,0,0),(0,0,1)])
    assert c.unit(a.bound(const))
    cols = [(0,0),(1,0),(2,0),(0,1),(1,1)]
    original = []
    source_rows = src['actual_h_one_all15_original_quadratics']
    for rec in source_rows:
        row = [a.Z]*5
        for (i,j,t),encoded in rec:
            top,bot = a.decode(encoded)
            scaled = c.mul(ell(top), c.inv(ell(bot)))
            at = cols.index((i,j))
            row[at] = c.add(row[at], c.mul(scaled, a.poly((2*S)**t)))
        row,_ = c.normalize(row, [])
        original.append(row)
    assert len(original) == 15
    rows, weights, rank, pivots, owners = c.gauss(original)
    assert rank == 3 and pivots == [3,4,2] and owners[:3] == [0,1,3]
    # Check all sixty residual coefficients with their explicit row weights.
    for i in range(rank, len(rows)):
        for j in range(5):
            result = a.Z
            for h in range(len(original)):
                if weights[i][h][0] and original[h][j][0]:
                    result = c.add(result, c.mul(weights[i][h], original[h][j]))
            assert result == rows[i][j]
    live = sum(len(G) for row in original+rows+weights for value in row for G in value)
    live += sum(len(v['real'])+len(v['den']) for row in source_rows for _,v in row)
    assert live <= 100000
    pairs = []
    for row in rows[rank:]:
        assert all(x == a.Z for x in row[2:])
        assert row[0][1] == row[1][1] == a.o
        A,rem = divmod(row[0][0], S)
        assert not rem and mul(A,S) == row[0][0]
        B,rem = divmod(row[1][0], (s-r)*N1)
        assert not rem and mul(B,(s-r)*N1) == row[1][0]
        pairs.append([A,B])

    def det(matrix, reduction=c.red):
        minors = {0:a.o}
        for row in matrix:
            nxt = {}
            for mask, minor in minors.items():
                for j,g in enumerate(row):
                    if not g or mask & (1<<j):
                        continue
                    m = mask | (1<<j)
                    sign = -1 if (mask >> j).bit_count()%2 else 1
                    nxt[m] = a.bound(nxt.get(m,a.z) + sign*reduction(mul(g,minor)))
            minors = nxt
        return minors.get((1<<len(matrix))-1,a.z)

    def resultant(f,g,var):
        df,dg = [int(P.degrees()[var]) for P in [f,g]]
        matrix = []
        for P,count,d in [(f,dg,df),(g,df,dg)]:
            row = [cc(P,var,i) for i in range(d,-1,-1)]
            matrix += [[a.z]*i + row + [a.z]*(count-i-1) for i in range(count)]
        return primitive(a,det(matrix))

    def strip(G,units):
        assert G
        for T in units:
            while not G%T:
                q = a.bound(G//T)
                assert mul(q,T) == G
                G = q
        return primitive(a,G)

    def monic(G,var):
        lc = cc(G,var,int(G.degrees()[var]))
        assert all(e[:4] == (0,0,0,0) for e in lc.to_dict())
        bar = subst(lc,4,-k-2)
        norm = c.red(mul(lc,bar))
        assert norm.is_constant() and norm
        value = c.red(mul(G,bar)/norm.leading_coefficient())
        assert cc(value,var,int(value.degrees()[var])) == a.o
        return value

    def gcd(G,T,var):
        base = a.C.gens()[var]
        G,T = monic(G,var),monic(T,var)
        while T:
            q, rem = a.z, G
            d = int(T.degrees()[var])
            while rem and int(rem.degrees()[var]) >= d:
                b = int(rem.degrees()[var])
                term = mul(cc(rem,var,b),base**(b-d))
                rem = c.red(a.bound(rem-mul(term,T)))
                assert not rem or int(rem.degrees()[var]) < b
                q = a.bound(q+term)
            assert c.red(a.bound(mul(q,T)+rem)) == G
            G,T = T,monic(rem,var) if rem else a.z
        return G

    small = [i for i,(A,B) in enumerate(pairs) if A.degrees()[0]<=2 and B.degrees()[0]<=1]
    assert small == [0,1,2,4,5,6,7]
    frame = [[cc(A,0,i) for i in range(3)]+[cc(B,0,i) for i in range(2)]
             for A,B in (pairs[i] for i in small)]
    for col in range(5):
        for gate in [s,r]:
            while all(not row[col]%gate for row in frame):
                for row in frame:
                    q = a.bound(row[col]//gate)
                    assert mul(q,gate) == row[col]
                    row[col] = q
    curve = s**3+2*s**2*r-3*s**2-3*s*r**3+2*s*r**2+r**3
    divisor = mul((s-r*r)**2,curve)
    para = []
    for ids in [[0,1,3,4,5],[2,3,4,5,6]]:
        raw = strip(det([frame[i] for i in ids]), [r,s,r-1,s-1,s+1,s-r])
        z,rem = divmod(raw,divisor)
        assert not rem and mul(divisor,z) == raw
        para.append(primitive(a,z))
    res0 = resultant(*para,1)
    assert strip(res0,[r,r-1,r+1]).degrees()[:4] == (0,0,0,0)
    rminus = [strip(subst(z,2,-a.o),[s-1]) for z in para]
    assert resultant(*rminus,1).degrees()[:4] == (0,0,0,0)
    # Thus away from the union only r=-1 was possible, and it contradicts the two lines.
    # Closed branch s=r^2. Here s-1 and s+1 imply r+1 and r^2+1 are units.
    sq = [[subst(g,1,r*r) for g in row] for row in pairs]
    def minor_sq(i,j):
        val = c.red(mul(sq[i][0],sq[j][1])-mul(sq[j][0],sq[i][1]))
        return strip(val,[r,r-1,r+1,r*r+1,M])
    t = minor_sq(0,2)
    sr1,sr2 = [resultant(t,g,0) for g in [minor_sq(0,4),minor_sq(1,2)]]
    sq_gcd = gcd(sr1,sr2,2)
    assert sq_gcd == r*(r*r-1)**4

    def on_curve(G):
        raw = c.red(G)
        q,h = divmod(raw,curve)
        assert a.bound(mul(q,curve)+h) == raw
        return a.bound(h)

    D = s*r
    Z = s*s+s*r+r*r
    four = []
    for zidx in small:
        A,B = pairs[zidx]
        assert int(A.degrees()[0]) == 2
        # D^2*A = N1*L modulo the cubic. The original second column
        # multiplies X'=(s-r)N1*X/S; hence both terms have a known N1 factor.
        L = on_curve(mul(D, cc(A,0,1)) + mul(cc(A,0,2), D*n+Z))
        assert on_curve(mul(D**2,A)-mul(N1,L)) == a.z
        V = on_curve(mul(D**2,B))
        four.append([cc(L,0,0),cc(L,0,1),cc(V,0,0),cc(V,0,1)])
    # Multiplication by this polynomial acts as r^3/s on the cubic.
    K,rem = divmod(r**3-curve,s)
    assert not rem and mul(s,K)+curve == r**3
    res_curve = []
    short = []
    for ids in [[0,1,2,3],[0,1,2,4]]:
        g = strip(det([four[i] for i in ids],on_curve),[r,r-1])
        # Lower the resultant matrix degrees by multiplying by the actual
        # inverse-s numerator, then cancelling powers of the known r unit.
        for _ in range(6):
            g = strip(on_curve(mul(g,K)),[r,r-1])
        short.append(g)
        res_curve.append(strip(resultant(g,curve,1),[r,r-1]))
    cgcd = gcd(*res_curve,2)
    assert cgcd == (r+1)**6
    last = gcd(subst(short[0],2,-a.o),subst(curve,2,-a.o),1)
    assert last == s-1
    assert time.monotonic()-start < 120
    signal.alarm(0)
    pins = [BASE, 'code/verify_first_I_diagonal_qplus_h_one_E_global_unit.py',
            'code/first_I_diagonal_qplus_r1_h0_finite_two_phase.py',
            'code/first_I_diagonal_qplus_general_h_zero_H_unit.py',
            'code/first_I_diagonal_A_zero_V_zero_global_two_annihilators.py']
    return {'pinned_sha256':{t:hashlib.sha256((ROOT/t).read_bytes()).hexdigest() for t in pins},
            'scope':'First I diagonal main P-unit actual general qplus h=1; arbitrary H; f=k^2+2k-1.',
            'ell_graph':[str(nn),str(dn)],'b_graph':str(2*S),
            'pivots_Y_XY_X2':pivots,'pivot_row_owners':owners,'phase_input_output_weight_terms':live,
            'residual_linear_pairs':[[str(g) for g in row] for row in pairs],
            'parent_two_minors_after_common_factor':list(map(str,para)),
            'parent_factor':str(divisor),'first_resultant':str(res0),
            's_r_squared_two_resultants':list(map(str,[sr1,sr2])),'s_r_squared_gcd':str(sq_gcd),
            'cubic_two_positive_minors':list(map(str,short)),
            'cubic_two_reduced_resultants':list(map(str,res_curve)), 'cubic_gcd':str(cgcd),
            'cubic_r_minus_one_gcd':str(last), 'E_global_AS_unit_general_qplus':True,
            'maxbits':a.maxbits,'native_products':a.products}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.generate:
        write_new_archive(ROOT/CERT,result)
    else:
        assert result == archive(CERT)
    print('PASS E global AS unit on actual general qplus, both parent loci empty')
