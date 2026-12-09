"""Classify all (1,9,13,17) cyclotomic Nakayama supports in order twenty."""

from functools import lru_cache
from itertools import combinations,permutations,product

import sympy as S
from flint import fmpz_mat

from semisimple_direct321_rank_one_support import binomial_consistency,cyclic_orbits
from verify_semisimple_direct321_bounded_spectra import quadratic_characters,koszul_positive
from verify_x_full22 import exact_hilbert_from_coefficients

W=(1,9,13,17)
MULT=(1,1,1,1)
REL=((2,1),(6,1),(10,2),(14,1),(18,1))
ORB=cyclic_orbits(MULT,20,W)
PAIRS={c:[(i,j) for i,j in product(range(4),repeat=2) if (W[i]+W[j])%20==c] for c,_ in REL}
u,q=S.symbols("u q")
phi=S.cyclotomic_poly(20,u)
K=S.QQ.algebraic_field(S.CRootOf(phi,0))
CYCLIC=(12,20,28,132,140)
BOUNDARY=(56,60,133,141,197,229,312,313)
ACCEPT=(476,477,509,991,1023)


def indices(mask):
    return [i for i in range(12) if mask>>i&1]


def normalized(mask):
    chosen=[]
    for i in indices(mask):
        if fmpz_mat([ORB[j][0] for j in chosen+[i]]).rank()>len(chosen):
            chosen.append(i)
    return chosen


def orbit(mask):
    keys=[o[2][0][0] for o in ORB]
    images=[]
    for n in (1,9,13,17):
        perm=[W.index(j*n%20) for j in W]
        images.append(sum(1<<keys.index(min(tuple(perm[j] for j in word) for word,_ in ORB[i][2]))
                          for i in indices(mask)))
    return tuple(sorted(set(images)))


def enumerate_support():
    assert tuple(r for r in quadratic_characters(MULT,20,W) if koszul_positive(MULT,20,W,r))==(REL,)
    assert len(ORB)==12
    selected=[]
    for mask in range(1,4096):
        picked=[ORB[i] for i in indices(mask)]
        if not binomial_consistency(picked,W,20,[r for r in REL if r[1]==1]):
            continue
        words={word for o in picked for word,_ in o[2]}
        if len({w[0] for w in words})<4:
            continue
        rect=[(p,r) for p in PAIRS[10] for r in PAIRS[10] if p+r in words]
        if not any(i!=j and p!=r for (i,p),(j,r) in combinations(rect,2)):
            continue
        selected.append(mask)
    assert len(selected)==67
    assert set(selected)=={m for k in CYCLIC+BOUNDARY+ACCEPT for m in orbit(k)}
    assert all(min(orbit(k))==k for k in CYCLIC+BOUNDARY+ACCEPT)
    for mask in CYCLIC:
        assert not mask&(1<<1|1<<11)
        words={word for i in indices(mask) for word,_ in ORB[i][2]}
        forced=set()
        for i,j in combinations(range(4),2):
            c=(W[i]+W[j])%20
            block=PAIRS[c] if c!=10 else [(i,j),(j,i)]
            left={w[:2] for w in words if w[:2] in block}
            if len(left)==1:forced.update(left)
        assert any(all(edge in forced for edge in zip(c,c[1:]+c[:1]))
                   for n in range(1,5) for c in permutations(range(4),n))


def parameters(mask):
    r,s,z=S.symbols("r s z")
    values={i:S.Integer(1) for i in normalized(mask)}
    extra={
      56:{4:1},60:{3:q,4:q},133:{7:u**18},141:{7:u**18,3:q},
      197:{7:u**18,6:q},229:{7:u**18,6:u**18},312:{4:1,8:q},313:{8:u**18,4:1},
      476:{3:z/s,4:r,6:s,7:z/r,8:z},
      477:{7:u**18,4:u**2*z,3:z/s,6:s,8:z},
      509:{7:u**18,6:u**18,4:u**2*z,3:u**2*z,8:z},
      991:{9:u**18,8:u**19,7:u**18,4:u,3:u**19/s,6:s},
      1023:{9:u**18,8:u**19,7:u**18,6:u**18,4:u,3:u}}
    values.update({i:S.sympify(v) for i,v in extra[mask].items()})
    assert set(values)==set(indices(mask))
    return values


def coordinate_matrices(mask,values):
    coeff={word:values[i]*u**(phase//2) for i in indices(mask) for word,phase in ORB[i][2]}
    return [S.Matrix([[coeff.get(l+r,0) for r in PAIRS[-c%20]] for l in PAIRS[c]]) for c,_ in REL]


def laurent_equations(vals,replacements,coordinates):
    output=[]
    for i,v in vals.items():
        if i not in coordinates:
            continue
        numerator=S.fraction(S.cancel(coordinates[i]-v.subs(replacements)))[0]
        if numerator!=0:
            output.append(numerator)
    return output


def check_phase_table(mask):
    vals=parameters(mask)
    coords={i:S.Symbol("z"+str(i)) for i in indices(mask) if i not in normalized(mask)}
    original={i:coords.get(i,S.Integer(1)) for i in indices(mask)}
    mats=coordinate_matrices(mask,original)
    minors=[]
    for M,(_,rank) in zip(mats,REL):
        for a in combinations(range(M.rows),rank+1):
            for b in combinations(range(M.cols),rank+1):
                p=S.rem(S.expand(M.extract(a,b).det()),phi,u)
                if p!=0 and p not in minors and -p not in minors:
                    minors.append(p)
    sat=S.Symbol("sat")
    gs=[*coords.values(),sat,u]
    units=sat*S.prod(coords.values())-1
    def basis(eqs):
        return list(S.groebner([phi,units,*eqs],*gs,domain=S.QQ,order="grevlex"))
    independent={v:coords[i] for i,v in vals.items() if i in coords and v.is_Symbol and v!=u}
    eqs=laurent_equations(vals,independent,coords)
    assert basis(minors)==basis(eqs),mask


def order_twenty_scalar(p):
    poly=S.Poly(S.rem(S.expand(p),phi,u),u)
    return K([K.dom.convert(c) for c in poly.all_coeffs()])


def boundary_hilbert(mask):
    vals=parameters(mask)
    varying=any(q in v.free_symbols for v in vals.values())
    field=K.frac_field(q) if varying else K

    def convert(p):
        if not varying:return order_twenty_scalar(p)
        return sum((field.convert(order_twenty_scalar(cf),K)*field.gens[0]**pw[0]
                    for pw,cf in S.Poly(p,q).terms()),field.zero)
    mats=coordinate_matrices(mask,vals)
    relations=[]
    for M,(ch,n) in zip(mats,REL):
        chosen=[]
        for row in M.tolist():
            v=[convert(p) for p in row]
            if not any(v):continue
            if not chosen or (len(chosen)==1 and any(chosen[0][i]*v[j]!=chosen[0][j]*v[i]
                                                     for i,j in combinations(range(len(v)),2))):
                chosen.append(v)
        assert len(chosen)==n
        for row in chosen:
            relations.append([(i,j,coef) for (i,j),coef in zip(PAIRS[-ch%20],row) if coef])
    degree=4 if mask in (229,313) else 3
    dims,_=exact_hilbert_from_coefficients(relations,field,degree)
    expected=37 if degree==4 else 21 if varying else 22
    assert dims[-1]==expected


def check_regular_supports():
    h=(1,2,2,4)
    for mask,count,snf in zip(ACCEPT,(1,4,4,2,4),((),(1,),(1,1),(1,1),(1,1,5))):
        assert len(orbit(mask))==count
        d=[ORB[i][0] for i in indices(mask)]
        assert all(row==(1,1,1,1) or sum(x*y for x,y in zip(row,h))<sum(h) for row in d)
        assert mask&476==476 and not mask&(1<<11)
        H=fmpz_mat([tuple(a-b for a,b in zip(row,d[0])) for row in d]).snf()
        assert tuple(H[j,j] for j in range(min(H.nrows(),H.ncols())) if H[j,j])==snf
        assert all(row in [ORB[i][0] for i in normalized(mask)] or row==tuple(a+b-c for a,b,c in
                       zip(ORB[1][0],ORB[2][0],ORB[0][0])) for row in d)


if __name__=="__main__":
    enumerate_support()
    for mask in BOUNDARY+ACCEPT:
        check_phase_table(mask)
    for mask in BOUNDARY:
        boundary_hilbert(mask)
    check_regular_supports()
    print("PASS: order 20 and all cyclotomic conjugates; all 4095 coefficient supports covered")
