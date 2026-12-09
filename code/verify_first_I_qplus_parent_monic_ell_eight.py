#!/usr/bin/env python3
"""Two independent degree-eight ell equations with everywhere unimodular lead pair."""
import argparse
import hashlib
import resource
import signal
import time

from fixed_certificate_archive import write_new_archive
from first_I_reflected_regular_points import ROOT, archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from verify_first_I_qplus_parent_dimension_two import BASE, CERT as JETS, det

CERT = 'certificates/first_I_qplus_parent_monic_ell_eight.json.gz'


def certify():
    start = time.monotonic()
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3,2*1024**3))
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    sources = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    jet = archive(JETS)
    assert jet['pinned_sha256'][BASE] == hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()
    assert set(jet['generic_divisorial_jets'])=={'ell','J'}
    M = []
    for row in sources['actual_original_physical_closed_Q']:
        values = [a.decode(t) for t in row]
        assert all(d==a.o for g,d in values)
        M.append([g for g,d in values])
    units = [s,r,s-1,s+1,r-1]
    cc = lambda G,i,d:coefficient(a,G,i,d)
    mul = a.pmul

    def lead(ids):
        ds = [[int(g.degrees()[3]) for g in M[i]] for i in ids]
        col = ds[0]
        row_weight = [row[0]-col[0] for row in ds]
        assert all(ds[i][j]==row_weight[i]+col[j] for i in range(9) for j in range(9))
        assert sum(row_weight)+sum(col)==14
        values = [[cc(M[ii][j],3,ds[i][j]) for j in range(9)] for i,ii in enumerate(ids)]
        powers = [0]*len(units)
        for direction in range(2):
            for i in range(9):
                loc = [(i,j) if direction==0 else (j,i) for j in range(9)]
                for z,unit in enumerate(units):
                    while all(not values[h][j]%unit for h,j in loc):
                        for h,j in loc:
                            q = a.bound(values[h][j]//unit)
                            assert mul(q,unit)==values[h][j]
                            values[h][j]=q
                        powers[z]+=1
        lc,terms = det(a,c,values)
        for z,unit in enumerate(units):
            while not lc%unit:
                q = a.bound(lc//unit)
                assert mul(q,unit)==lc
                powers[z]+=1
                lc=q
        p = primitive(a,lc)
        scale = lc.leading_coefficient()/p.leading_coefficient()
        assert mul(a.C.constant(scale),p)==lc
        assert p.degrees()[0]==p.degrees()[2]==p.degrees()[3]==0
        return p,{'rows':ids,'primitive_leading_polynomial':str(p),
                  'base_unit_powers':powers,'rational_scale':str(scale),'all_determinant_layer_terms':terms}

    common = [0,1,2,3,4,5,10,7]
    P,first = lead(common+[8])
    Q,second = lead(common+[9])
    assert [p.degrees()[1] for p in [P,Q]] == [4,5]

    def invert_const(g):
        assert all(m[:4]==(0,0,0,0) for m in g.to_dict())
        bar = a.bound(cc(g,4,0)+mul(-2-k,cc(g,4,1)))
        norm = c.red(mul(g,bar))
        assert norm and norm.is_constant()
        inv = a.bound(bar/norm.leading_coefficient())
        assert c.red(mul(inv,g))==a.o
        return inv

    # The extended Euclidean algorithm is over K[s] and only inverts elements of K.
    A,B=Q,P
    aa,ab=a.z,a.o
    ba,bb=a.o,a.z
    while B:
        d=int(B.degrees()[1])
        inv = invert_const(cc(B,1,d))
        rem,quot=A,a.z
        while rem and int(rem.degrees()[1])>=d:
            e=int(rem.degrees()[1])
            t=c.red(mul(mul(cc(rem,1,e),s**(e-d)),inv))
            rem=c.red(a.bound(rem-mul(t,B)))
            assert not rem or rem.degrees()[1]<e
            quot=a.bound(quot+t)
        assert c.red(a.bound(mul(quot,B)+rem))==A
        A,B=B,rem
        aa,ba=ba,c.red(a.bound(aa-mul(quot,ba)))
        ab,bb=bb,c.red(a.bound(ab-mul(quot,bb)))
    assert A.degrees()[1]==0
    inv = invert_const(A)
    U,V = c.red(mul(aa,inv)), c.red(mul(ab,inv))
    assert c.red(a.bound(mul(U,P)+mul(V,Q)))==a.o
    assert time.monotonic()-start<120
    signal.alarm(0)
    pins=[BASE,JETS,'code/verify_first_I_qplus_parent_dimension_two.py',
          'code/verify_first_I_qplus_parent_monic_ell_eight.py']
    return {'pinned_sha256':{t:hashlib.sha256((ROOT/t).read_bytes()).hexdigest() for t in pins},
            'leading_records':[first,second],'base_units':list(map(str,units)),
            'bezout_weights_in_K_s':[str(U),str(V)],'ambient_monic_ell_degree':8,
            'maxbits':a.maxbits,'native_products':a.products}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate',action='store_true')
    args=parser.parse_args()
    result=certify()
    if args.generate:
        write_new_archive(ROOT/CERT,result)
    else:
        assert result==archive(CERT)
    print('PASS general qplus global monic ell of degree eight over n,s,r,k')
