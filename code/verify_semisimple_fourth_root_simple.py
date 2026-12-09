"""Exhaust supports and all closed phases of the simple spectrum (1,i,-1,-i)."""
from itertools import combinations, product
from functools import cache
import subprocess

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from flint import fmpz_mat

from semisimple_direct321_rank_one_support import binomial_consistency, supported_orbits
from semisimple_eighth_root_support import normalized
from verify_scalar_quarter_onepoint_ci_complete import singular_command
from verify_semisimple_direct321_bounded_spectra import koszul_positive, quadratic_characters
from verify_semisimple_orders_five_ten import exponential_quotient


WEIGHTS = (0,1,2,3)
MULT = (1,1,1,1)
RANKS = (((1,2),(2,2),(3,2)), ((0,2),(1,1),(2,2),(3,1)), ((0,2),(1,2),(3,2)))
MASKS = ((126,127,219,254),(),(315,359,367,375,487))
PAIRS = list(product(range(4),repeat=2))
t = sp.Symbol("t")
I = sp.I


@cache
def orbits(chart):
    return supported_orbits(MULT,4,WEIGHTS,RANKS[chart])


def candidates(chart):
    source = orbits(chart)
    rank_one = [r for r in RANKS[chart] if r[1]==1]
    for m in range(1,1<<len(source)):
        picked = [orb for j,orb in enumerate(source) if m & (1<<j)]
        words = {w for orb in picked for w,_ in orb[2]}
        if len({w[0] for w in words}) < 4:
            continue
        support = {w[:2] for w in words}
        if exponential_quotient(set(PAIRS)-support):
            continue
        if not binomial_consistency(picked,WEIGHTS,4,rank_one):
            continue
        if any(rank==2 and not any(a[:2]!=b[:2] and a[2:]!=b[2:] for a,b in combinations(
                (w for w in words if sum(w[:2])%4==h),2)) for h,rank in RANKS[chart]):
            continue
        yield m


def phase_ideal(mask, c):
    if mask==126:
        return [c[6]-c[5]**2,c[3]*c[6]-1,(c[2]*c[5])**2-1]
    if mask in (127,254):
        sign = 1 if mask==127 else -1
        return [c[6]-c[5]**2,c[3]-c[6],c[2]-sign*c[5],c[5]**4-1]
    if mask==219:
        return [c[6]-c[7],c[3]+c[7],c[7]**2+1]
    if mask==315:
        return [c[1]+c[5],c[8]+I,c[5]**2+1]
    if mask==359:
        return [c[8]-c[6]**2,c[1]*c[8]-I,(c[2]*c[6])**2-1]
    if mask in (367,375):
        sign = 1 if mask==367 else -1
        return [c[8]-c[6]**2,c[1]+I*c[8],c[2]-sign*I*c[6],c[6]**4+1]
    if mask==487:
        return [c[8]-c[6]**2,c[1]+c[8],(c[2]*c[6])**2-1,c[6]**4+I]
    raise ValueError(mask)


def parametrize(mask, sign):
    if mask==126:
        return {5:t,6:t**2,3:t**-2,2:sign/t},0
    if mask in (127,254):
        return {5:t,6:t**2,3:t**2,2:t if mask==127 else -t},t**4-1
    if mask==219:
        return {7:t,6:t,3:-t},t**2+1
    if mask==315:
        return {5:t,1:-t,8:-I},t**2+1
    if mask==359:
        return {6:t,8:t**2,1:I/t**2,2:sign/t},0
    if mask in (367,375):
        return {6:t,8:t**2,1:-I*t**2,2:I*t if mask==367 else -I*t},t**4+1
    if mask==487:
        return {6:t,8:t**2,1:-t**2,2:sign/t},t**4+I
    raise ValueError(mask)


def singular(expr):
    return str(expr).replace("**","^").replace("I","ii").replace(" ","")


def native_rank(chart, mask):
    source = orbits(chart)
    present, basis = normalized(source,mask)
    coeffs = {j:sp.Integer(1) if j in basis else sp.Symbol("v"+str(j)) for j in present}
    words = {word:coeffs[j]*I**(phase//2) for j in present for word,phase in source[j][2]}
    variables = [str(coeffs[j]) for j in present if j not in basis]
    commands = ["ring R=(0,ii),("+",".join(variables+["sat"])+"),dp; minpoly=ii^2+1;"]
    minors = []
    for h,rank in RANKS[chart]:
        a = [p for p in PAIRS if sum(p)%4==h]
        b = [p for p in PAIRS if sum(p)%4==-h%4]
        name = "M"+str(h)
        commands.append("matrix "+name+"[4][4]="+",".join(singular(words.get(p+q,0)) for p in a for q in b)+";")
        minors.append(f"minor({name},{rank+1})")
    saturation = "*".join(["sat",*variables])+"-1"
    commands.append("ideal F="+",".join([saturation,*minors])+"; ideal G=std(F);")
    if mask in MASKS[chart]:
        target = [saturation,*map(singular,phase_ideal(mask,coeffs))]
        commands.append("ideal B="+",".join(target)+"; ideal H=std(B);")
        cond = "size(reduce(F,H))==0 && size(reduce(B,G))==0"
    else:
        cond = "reduce(poly(1),G)==0"
    commands.append(f'if ({cond}){{print("CHECK_{chart}_{mask}");}}kill R;')
    return "\n".join(commands)


def check_regular(chart,mask,sign):
    source = orbits(chart)
    active,basis = normalized(source,mask)
    vals, polynomial = parametrize(mask,sign)
    assert set(vals)==set(active)-set(basis)
    coeffs = {j:vals.get(j,sp.Integer(1)) for j in active}

    def reduce(expr):
        n,d = sp.fraction(sp.cancel(expr))
        if polynomial:
            return sp.rem(n*sp.invert(d,polynomial,t),polynomial,t).expand()
        return sp.cancel(expr)

    def unit(expr):
        val = reduce(expr)
        if polynomial:
            return sp.degree(sp.gcd(val,polynomial,t),t)==0
        num,den = sp.fraction(val)
        return bool(val) and all(len(sp.Poly(v,t).terms())==1 for v in (num,den))

    assert all(reduce(f)==0 for f in phase_ideal(mask,coeffs))
    degrees = [source[j][0] for j in active]
    short = fmpz_mat([source[j][0] for j in basis])
    assert short.hnf().tolist()[:len(basis)] == fmpz_mat(degrees).hnf().tolist()[:len(basis)]
    differences = sp.Matrix([[p-q for p,q in zip(row,degrees[0])] for row in degrees[1:]])
    smith = [abs(v) for v in smith_normal_form(differences,domain=sp.ZZ).diagonal() if v]
    assert smith==([2] if mask in (126,359) else [1,2])
    words = {w:coeffs[j]*I**(p//2) for j in active for w,p in source[j][2]}
    assert {sum(l%2 for l in w) for w in words}==({2,4} if mask==487 else {2})
    assert len({w[0] for w in words})==4
    blocks = [[p for p in PAIRS if (p[0]%2,p[1]%2)==pattern] for pattern in ((0,0),(1,1),(0,1),(1,0))]
    def block(a,b):
        return sp.Matrix([[words.get(p+q,0) for q in blocks[b]] for p in blocks[a]])
    for a,b in ((0,1),(1,0)):
        pure = block(a,b)
        for cols in combinations(range(4),2):
            for rows in combinations(range(4),2):
                assert reduce(pure[rows,cols].det())==0
        assert any(unit(sp.Matrix(2,2,row).det()) for row in pure.tolist())
    for pattern in (2,3):
        assert unit(block(pattern,pattern).det())
    # The rank upper bound, verified by the chart ideal, together with these
    # four units gives total rank six, even when the V^4 component is present.


if __name__=="__main__":
    assert tuple(r for r in quadratic_characters(MULT,4,WEIGHTS) if koszul_positive(MULT,4,WEIGHTS,r))==RANKS
    command,env = singular_command()
    for chart,number in enumerate((132,52,598)):
        masks = list(candidates(chart))
        assert len(masks)==number and set(MASKS[chart])<=set(masks)
        script = "\n".join(native_rank(chart,m) for m in masks)+"\nquit;\n"
        result = subprocess.run(command,input=script,text=True,capture_output=True,env=env,timeout=180,check=True)
        assert not any(line.lstrip().startswith("?") for line in result.stdout.splitlines()), result.stdout[-800:]
        assert {line for line in result.stdout.splitlines() if line.startswith("CHECK_")}=={f"CHECK_{chart}_{m}" for m in masks}
        for mask in MASKS[chart]:
            for sign in ((1,-1) if mask in (126,359,487) else (1,)):
                check_regular(chart,mask,sign)
    print("PASS all regular simple fourth-root coefficients: four tori and 28 isolated classes, diagonal automorphisms")
