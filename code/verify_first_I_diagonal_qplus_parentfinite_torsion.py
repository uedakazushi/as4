#!/usr/bin/env python3
"""Rule out all root-of-unity ratios r on the original finite H=0 parent."""
import argparse
from collections import Counter
import functools
import gzip
import hashlib
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import resource
import signal
import subprocess
import tempfile

import verify_first_I_diagonal_qplus_parentfinite as parent

ROOT = parent.ROOT
CPP = ROOT / 'code/first_I_diagonal_qplus_parentfinite_torsion.cpp'
GOLD = ROOT / 'certificates/first_I_diagonal_qplus_parentfinite_torsion.json'
DEGREE_BOUND = 4 * 10514
FIRST_PRIMES = [2,3,5,7,11,13,17]


def input_terms():
    raw = (ROOT / parent.BASE).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == parent.SHA
    base = json.loads(gzip.decompress(raw))
    frame = base['fresh_global_parent_rational_Cramer_frame_original_rank_two_unique_phase']
    rows = [[parent.parse_base(expr) for expr in row] for row in frame['actual_five_quadratic_coefficient_rows']]
    output = []
    scales = []
    for i, triple in enumerate([(0,1,2),(0,1,3),(0,2,4)]):
        terms = parent.minor(rows, triple).to_dict()
        den = lcm(*(int(c.denominator) for c in terms.values()))
        nums = [int(c*den) for c in terms.values()]
        common = functools.reduce(gcd, nums)
        scales.append([common,den])
        for monomial,c in sorted(terms.items()):
            v = int(c*den)//common
            assert common*v == c*den and abs(v)<2**30
            output.append(' '.join(map(str,[i,*monomial,v])))
    return str(len(output))+'\n'+'\n'.join(output)+'\n', scales


def admissible_orders():
    # At most six distinct prime divisors. Thus n/phi(n) <= the product
    # of p/(p-1) over the first six primes, including the case n=1.
    assert prod(p-1 for p in FIRST_PRIMES)>DEGREE_BOUND
    top = DEGREE_BOUND*prod(FIRST_PRIMES[:-1])//prod(p-1 for p in FIRST_PRIMES[:-1])
    phi = list(range(top+1))
    for p in range(2,top+1):
        if phi[p] == p:
            for m in range(p,top+1,p):
                phi[m] -= phi[m]//p
    return [d for d in range(5,top+1) if d!=6 and phi[d]<=DEGREE_BOUND],top


@functools.lru_cache(maxsize=50000)
def prime_divisors(n):
    out=[]
    x=2
    while x*x<=n:
        if not n%x:
            out.append(x)
            while not n%x:
                n//=x
        x=3 if x==2 else x+2
    if n>1:
        out.append(n)
    return out


@functools.lru_cache(maxsize=100000)
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def next_witness(d,skip):
    order=lcm(d,8)
    mult=max(1,(500+order-1)//order)
    while True:
        p=1+order*mult
        mult+=1
        assert p<1000000000
        if prime(p):
            if skip:
                skip-=1
                continue
            break
    for g in range(2,p):
        z=pow(g,(p-1)//order,p)
        if all(pow(z,order//q,p)!=1 for q in prime_divisors(order)):
            break
    assert pow(z,order,p)==1
    r=pow(z,order//d,p)
    a=(r+pow(r,-1,p))%p
    z8=pow(z,order//8,p)
    root2=(z8+pow(z8,-1,p))%p
    assert root2*root2%p==2
    ks=[(-1-root2)%p,(-1+root2)%p]
    return p,z,a,ks


def native(binary,terms,cases):
    text=''.join(f'{d} {p} {a} {k}\n' for d,p,a,k in cases)
    run=subprocess.run([binary],input=terms+text,capture_output=True,text=True,check=True,timeout=115)
    result=[tuple(map(int,x.split())) for x in run.stdout.splitlines()]
    assert len(result)==len(cases) and all(tuple(c)==r[:4] and r[4] in (0,1) for c,r in zip(cases,result))
    return [r[4] for r in result]


def verify(generate):
    fixed=None if generate else json.loads(GOLD.read_text())
    terms,scales=input_terms()
    orders,top=admissible_orders()
    fingerprint=hashlib.sha256()
    exceptions={} if generate else fixed['extra_split_primes_skipped']
    maxprime=0
    with tempfile.TemporaryDirectory() as work:
        binary=Path(work)/'parentfinite_torsion'
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-Wextra','-Werror',str(CPP),'-o',str(binary)],check=True,timeout=30)
        # Negative/positive controls include a nonunit boundary trace and the
        # previously checked 202x202 matrix at a=17.
        assert native(binary,terms,[(1,65537,0,4079),(1,65537,17,4079)])==[0,1]
        for offset in range(0,len(orders),2048):
            group=orders[offset:offset+2048]
            todo=group[:]
            accepted={}
            while todo:
                cells=[];data={}
                for d in todo:
                    p,z,a,ks=next_witness(d,exceptions.get(str(d),0))
                    cells.extend((d,p,a,k) for k in ks)
                    data[d]=(p,z,a,ks)
                results=native(binary,terms,cells)
                retry=[]
                for i,d in enumerate(todo):
                    if results[2*i:2*i+2]==[1,1]:
                        accepted[d]=data[d]
                    else:
                        assert generate,'fixed rank witness failed'
                        exceptions[str(d)]=exceptions.get(str(d),0)+1
                        assert exceptions[str(d)]<=12
                        retry.append(d)
                todo=retry
            for d in group:
                p,z,a,ks=accepted[d]
                maxprime=max(maxprime,p)
                fingerprint.update(f'{d},{p},{z},{a},{ks[0]},{ks[1]}\n'.encode())
            if offset%16384==0:
                print('checked',offset+len(group),'/',len(orders),flush=True)
    out={'parent_result_sha256':hashlib.sha256(parent.GOLD.read_bytes()).hexdigest(),
         'parent_verifier_sha256':hashlib.sha256(Path(parent.__file__).read_bytes()).hexdigest(),
         'native_sha256':hashlib.sha256(CPP.read_bytes()).hexdigest(),
         'projection_bound_per_k':10514,'phi_bound':DEGREE_BOUND,'order_sieve_upper_bound':top,
         'actual_orders_tested':len(orders),'largest_tested_order':max(orders),
         'separately_known_excluded_orders':[1,2,3,4,6],'two_conjugate_rank_tests':2*len(orders),
         'primitive_source_scales_numerator_denominator':scales,'largest_split_prime':maxprime,
         'extra_split_primes_skipped':exceptions,'ordered_validated_witnesses_sha256':fingerprint.hexdigest()}
    if generate:
        with GOLD.open('x') as f:
            json.dump(out,f,indent=2);f.write('\n')
    else:
        assert out==fixed
    print({k:v for k,v in out.items() if k not in ('extra_split_primes_skipped','primitive_source_scales_numerator_denominator')},flush=True)


if __name__=='__main__':
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(600)
    parser=argparse.ArgumentParser()
    parser.add_argument('--generate',action='store_true')
    verify(parser.parse_args().generate)
