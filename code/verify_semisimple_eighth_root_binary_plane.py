"""All pure-odd order-eight (2,1,1) spectra, including the low-rank balanced stratum."""
from functools import cache
from itertools import combinations,product

import sympy as S
from flint import fmpz_mat
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_direct323_order16_supports import matching,minor_coefficients,polynomial_growth
from semisimple_direct325_repeated_order16_supports import rectangle_masks
from semisimple_direct321_rank_one_support import supported_orbits
from verify_semisimple_direct321_bounded_spectra import koszul_positive,quadratic_characters


WEIGHTS=((1,3,5),(1,3,7),(1,5,7))
WORD_LISTS=("aaad aabd aacc aadb abad abbd abcc abdb acbc accb adbb addd bbbd bbcc bddd",
            "aacc aadd abcc abdd acbc accb adad adbd addb bbcc bbdd bdbd cccd cddd",
            "aaac aabc aacb aadd abac abbc abcb abdd acbb accc adad adbd addb bbbc bbdd bccc bdbd")
MULT=(2,1,1)


@cache
def source(p):
    ww=WEIGHTS[p]
    ranks=[r for r in quadratic_characters(MULT,8,ww) if koszul_positive(MULT,8,ww,r)]
    assert len(ranks)==1
    ranks=ranks[0]
    orbits=supported_orbits(MULT,8,ww,ranks)
    names=["".join("abcd"[j] for j in o[2][0][0]) for o in orbits]
    assert names==WORD_LISTS[p].split()
    w=(ww[0],)+ww
    coeff={word:(i,ph//2) for i,o in enumerate(orbits) for word,ph in o[2]}
    matrices={}
    for h,_ in ranks:
        rows=[x for x in product(range(4),repeat=2) if sum(w[i] for i in x)%8==h]
        cols=[x for x in product(range(4),repeat=2) if sum(w[i] for i in x)%8==-h%8]
        table={(i,j):coeff[a+b] for i,a in enumerate(rows) for j,b in enumerate(cols) if a+b in coeff}
        matrices[h]=rows,cols,table
    return orbits,ranks,matrices


def prepared_minors(ranks,matrices):
    tests=[]
    for h,rank in ranks:
        if h>4:
            continue
        rows,cols,entries=matrices[h]
        # Embed zeta_8 into zeta_16 as the square of the latter.
        lifted={pos:(i,2*phase) for pos,(i,phase) in entries.items()}
        for rr,cc in product(combinations(range(len(rows)),rank+1),combinations(range(len(cols)),rank+1)):
            terms=minor_coefficients(lifted,rr,cc)
            if terms:
                tests.append([(sum(1<<i for i in set(mon)),mon,cf) for mon,cf in terms])
    return tests


def graph_obstructions(mask,ranks,matrices):
    forced=set()
    used=set()
    for h,rank in ranks:
        rows,cols,table=matrices[h]
        edges=tuple((i,j) for (i,j),(v,_) in table.items() if mask>>v&1)
        if matching(edges)<rank:
            return True
        for i in {a for a,b in edges}:
            used.add(rows[i])
            if matching((a,b) for a,b in edges if a!=i)<rank:
                forced.add(rows[i])
    return not polynomial_growth(used,forced)


def torus_conditions(mask,tests,count):
    powers=[]
    phases=[]
    for test in tests:
        live=[(mon,cf) for bits,mon,cf in test if mask&bits==bits]
        if len(live)==1:
            return False
        if len(live)!=2:
            continue
        (m,c),(n,d)=live
        a=[(i,v) for i,v in enumerate(c) if v]
        b=[(i,v) for i,v in enumerate(d) if v]
        if len(a)==len(b)==1 and abs(a[0][1])==abs(b[0][1]):
            powers.append([m.count(i)-n.count(i) for i in range(count)])
            phases.append([a[0][0]-b[0][0]+(8 if a[0][1]*b[0][1]>0 else 0)])
    if not powers:
        return True
    h,t=fmpz_mat(powers).hnf(transform=True)
    angles=t*fmpz_mat(phases)
    return all(any(h[i,j] for j in range(count)) or angles[i,0]%16==0 for i in range(h.nrows()))


def masks(p):
    orbits,ranks,matrices=source(p)
    degrees={}
    for i,o in enumerate(orbits):
        degrees[o[0]]=degrees.get(o[0],0)|(1<<i)
    low=[]
    for size in range(1,len(degrees)+1):
        for ds in combinations(degrees,size):
            rank=fmpz_mat(ds).rank()
            if rank<3 and fmpz_mat(list(ds)+[MULT]).rank()==rank:
                low.append(set(ds))
    assert low==([{(2,2,0),(2,0,2)}] if p==1 else [])
    tests=prepared_minors(ranks,matrices)
    rank_one=next((h for h,d in ranks if d==1),None)
    permitted=range(1,1<<len(orbits)) if rank_one is None else rectangle_masks(*matrices[rank_one],len(orbits))
    names=WORD_LISTS[p].split()
    anchor=[i for i,o in enumerate(orbits) if o[0][0]==1]
    chosen=[]
    for mask in permitted:
        ds=[d for d,bits in degrees.items() if bits&mask]
        if fmpz_mat(ds).rank()!=3:
            continue
        if p!=1:
            assert len(anchor)==2
            if not(mask>>anchor[0]&1) or mask>>anchor[1]&1:
                continue
            z="c" if p==0 else "d"
            if mask>>names.index("bb"+z+z)&1 and mask>>names.index("ab"+z+z)&1:
                continue
        if graph_obstructions(mask,ranks,matrices):
            continue
        if torus_conditions(mask,tests,len(orbits)):
            chosen.append(mask)
    assert tuple(sorted(chosen))==((4064,4095),(),(7136,8191,73727))[p]
    return chosen


def coefficient_certificate(p,mask):
    orbits,ranks,matrices=source(p)
    ii=[i for i in range(len(orbits)) if mask>>i&1]
    degrees=[tuple(o[2][0][0].count(k) for k in range(4)) for o in orbits]
    bs=[]
    for i in ii:
        if fmpz_mat([degrees[j] for j in bs+[i]]).rank()>len(bs):
            bs.append(i)
    variables={i:"v"+str(i) for i in ii if i not in bs}
    c=lambda i:variables.get(i,"1")
    ls=["ring R=(0,u),("+",".join([*variables.values(),"sat"])+"),dp;","minpoly=u^4+1;"]
    minors=[]
    for h,rank in ranks:
        rr,cc,entries=matrices[h]
        mat="M"+str(h)
        ls.append(f"matrix {mat}[{len(rr)}][{len(cc)}];")
        for (a,b),(i,phase) in entries.items():
            if i in ii:
                ls.append(f"{mat}[{a+1},{b+1}]=u^{phase}*{c(i)};")
        if min(len(rr),len(cc))>rank:
            minors.append(f"minor({mat},{rank+1})")
    sat="sat*"+"*".join(variables.values())+"-1"
    ls.append("ideal E="+",".join([*minors,sat])+";ideal G=std(E);")
    if mask==73727:
        ls.append('if (reduce(1,G)==0){print("DONE");}')
    elif mask in (4095,8191):
        second=7 if p==0 else 6
        ls.extend([f"ideal L=E,{c(5)}-u*{c(second)};",
                   'if (reduce(1,std(L))==0){print("DONE");}'])
    else:
        extra=(10,7,9,8) if p==0 else (8,6,12,11)
        a,b,d,r=map(c,extra)
        eqs=[a+"-1",b+"-"+d,d+"-"+r+"^2",r+"^4-1"]
        ls.extend(["ideal P="+",".join([*eqs,sat])+";ideal B=std(P);",
                   'if (size(reduce(P,G))==0 && size(reduce(E,B))==0){print("DONE");}'])
    singular_reduction(ls,"DONE")


def ore_rows(p):
    orbits,ranks,matrices=source(p)
    t=S.Symbol("t")
    field=S.QQ.algebraic_field(S.CRootOf(t**4+1,0))
    z=field.unit
    delta=z**(3 if p==0 else 7)
    alphabet="abcd" if p==0 else "abdc"
    for rho in (z**0,z**2,z**4,z**6):
        prescribed={"abbd":1,"abcc":1,"addd":1,"abdb":rho**2,"accb":rho**2,"acbc":rho,"adbb":1}
        v=[field.convert(prescribed.get("".join(alphabet[j] for j in o[2][0][0]),0)) for o in orbits]
        native=[]
        for h,rank in ranks:
            rr,cc,entries=matrices[h]
            M=DomainMatrix([[v[entries[i,j][0]]*z**entries[i,j][1] if (i,j) in entries else field.zero
                             for j in range(len(cc))] for i in range(len(rr))],(len(rr),len(cc)),field)
            pivot=M.transpose().rref()[1]
            assert len(pivot)==rank
            for i in pivot:
                native.append({"".join(alphabet[x] for x in q):coef for q,coef in zip(cc,M.to_list()[i]) if coef})
        expected=[{"ad":1,"da":z},{"ac":1,"ca":-delta/rho},{"ab":1,"ba":-z*rho**2},
                  {"bb":1,"dd":1},{"bc":1,"cb":rho},{"bd":1,"db":rho**2,"cc":1}]
        allrows=[[field.convert(row.get(i+j,0)) for i,j in product("abcd",repeat=2)] for row in native+expected]
        assert DomainMatrix(allrows,(12,16),field).rank()==6


if __name__=="__main__":
    for p in range(3):
        for mask in masks(p):
            coefficient_certificate(p,mask)
        if p!=1:
            ore_rows(p)
    print("PASS: all three (2,1,1) odd order-eight Galois types: Clifford--Ore and balanced twists")
