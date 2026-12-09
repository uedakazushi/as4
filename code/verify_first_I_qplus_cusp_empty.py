#!/usr/bin/env python3
"""Exclude s²+r³=0 by the true reciprocal of its parent eliminant."""
import math
import resource
import signal
import subprocess
import tempfile
import time
from pathlib import Path

from flint import fmpz_poly, nmod_poly
from first_I_qplus_cusp_eliminants import reconstruct, sources
from verify_first_I_qplus_projection_diagonal_contact import hull, min_resultant

T=fmpz_poly([0,1])
ZERO=fmpz_poly([])
ONE=fmpz_poly([1])
# The centres are rational functions num/den; each den is a unit at its site.
SITES=[
    (None,ZERO,ONE,0), (T,ZERO,ONE,96),
    (T-1,-ONE,ONE,90), (T-1,3*ONE,ONE,20), (T+1,-ONE,ONE,18),
    (T*T+1,T-T*T-1,T,18), (T*T+T+1,T*T-T**4-1,T*T,32),
    (T*T+T+1,3*ONE,ONE,6),
]
P=65537
KMOD=4079


def component_rows(coeffs,component):
    n_degree,t_degree=(max(key[j] for key in coeffs) for j in (0,1))
    return [fmpz_poly([coeffs.get((i,j),(0,0))[component] for j in range(t_degree+1)])
            for i in range(n_degree+1)]


def truncated_valuations(polys,gate,num,den,cap):
    if gate is None:
        return [-f.degree() if f else 9999 for f in polys]
    if gate==T:
        return [next((i for i,x in enumerate(f.coeffs()) if x),9999) for f in polys]
    modulus=gate**cap
    degree=len(polys)-1
    factors=[f%modulus for f in polys]
    if num:
        # Coefficients of den^degree T_i(n+num/den,t), modulo gate^cap.
        nums,dens=[ONE],[ONE]
        for i in range(degree):
            nums.append(nums[-1]*num%modulus)
            dens.append(dens[-1]*den%modulus)
        factors=[sum((math.comb(i,j)*factors[i]*(nums[i-j]*dens[degree-i+j]%modulus)
                      for i in range(j,degree+1)),ZERO)%modulus for j in range(degree+1)]
    vals=[]
    for g in factors:
        val=0
        while val<cap and not g%gate:
            g=g//gate
            val+=1
        vals.append(val)
    return vals


def newton_profiles(coeffs):
    rows=[component_rows(coeffs,c) for c in (0,1)]
    profiles=[]
    for site in SITES:
        u,v=(truncated_valuations(cols,*site) for cols in rows)
        profiles.append(hull([(i,min(a,b)) for i,(a,b) in enumerate(zip(u,v))]))
    return profiles


def modular_outer(inputs):
    assert (KMOD*KMOD+2*KMOD-1)%P==0
    lines=[]
    rows=[]
    for coeffs in inputs:
        ndeg,tdeg=(max(key[j] for key in coeffs) for j in (0,1))
        lines.append(f'{ndeg} {tdeg}')
        polys=[]
        for i in range(ndeg+1):
            cs=[(a+KMOD*b)%P for a,b in (coeffs.get((i,j),(0,0)) for j in range(tdeg+1))]
            lines.append(' '.join(map(str,cs)))
            polys.append(nmod_poly(cs,P))
        rows.append(polys)
    cpp=Path(__file__).with_name('first_I_qplus_cusp_modular_resultant.cpp')
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cusp_resultant'
        subprocess.run(['g++','-O3','-std=c++17',str(cpp),'-o',str(exe)],check=True,timeout=120)
        res=subprocess.run([str(exe)],input='\n'.join(lines),text=True,
                           capture_output=True,check=True,timeout=120)
    cs=[int(x) for x in res.stdout.split()]
    assert len(cs)==65536 and 321*88+474*54<len(cs)
    E=nmod_poly(cs,P)
    assert E.degree()==49070
    for value in (2,7,17):
        a,b=(nmod_poly([f(value) for f in row],P) for row in rows)
        assert (a.degree(),b.degree())==(54,88) and a.resultant(b)==E(value)
    t=nmod_poly([0,1],P)
    divisor=t**4764*(t-1)**3456*(t+1)**133*(t*t+1)**132*(t*t+t+1)**619
    residual,rem=divmod(E,divisor)
    assert not rem and residual.degree()==39215 and residual[0]
    assert residual.gcd(nmod_poly(list(reversed(residual.coeffs())),P))==1
    print('PASS cusp projection degree 39215, gcd with the true reciprocal equals 1',flush=True)


def check():
    start=time.monotonic()
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    forms=sources()
    parts=[reconstruct(forms,index) for index in (0,2)]
    signal.alarm(120)
    profiles=[newton_profiles(part) for part in parts]
    bounds=[min_resultant(a,b) for a,b in zip(*profiles)]
    assert bounds==[-49070,4764,3432,24,133,132,615,4],bounds
    # Adding local contributions at different n residues requires unit leading
    # coefficients and integral roots at t=1 and t²+t+1.
    for j in (2,3,6,7):
        assert all(row[j][-1][1]==0 and min(v for i,v in row[j])==0 for row in profiles)
    print('PASS exact cusp outer Newton bounds',list(map(int,bounds)),flush=True)
    signal.alarm(120)
    modular_outer(parts)
    signal.alarm(0)
    elapsed=time.monotonic()-start
    assert elapsed<600
    print(f'PASS cusp exclusion, {elapsed:.1f}s',flush=True)


if __name__=='__main__':
    check()
