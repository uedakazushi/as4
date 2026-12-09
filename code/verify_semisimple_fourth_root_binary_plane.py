"""Five repeated-plane order-four reference spectra: full quartic support and PBW/central charts."""
from functools import cache
from itertools import combinations,product

import sympy as S
from flint import fmpz_mat
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_direct321_rank_one_support import supported_orbits
from semisimple_direct325_repeated_order16_supports import rectangle_masks,vector_pairs
from verify_semisimple_direct321_bounded_spectra import koszul_positive,quadratic_characters
from verify_semisimple_eighth_root_binary_plane import graph_obstructions,prepared_minors,torus_conditions
from verify_x_full22 import exact_hilbert_from_coefficients


WEIGHTS=((0,1,2),(1,0,2),(1,0,3),(1,2,3),(2,0,1))
MASKS=((2032,2033,2040,2041),(929,933,3265,3273,3937,3949,4077,17953,18341,18753,19913,20461),
       (1912,2047),(1912,2047),(4064,4066,4093,4094,4095))
WORDS=("aaab aabb aadd abab abbb abdd accd acdc adbd adcc addb bbdd bccd bcdc bdcc dddd",
       "aaab aabb aacd aadc abbb abcd abdc acad acbd acdb adbc adcb bbcd bbdc bcbd",
       "aaab aabb aadd abbb abdd accd acdc adad adbd adcc addb bbdd bccd bcdc bdbd bdcc",
       "aaab aabb aadd abbb abdd accd acdc adad adbd adcc addb bbdd bccd bcdc bdbd bdcc cccc",
       "aaaa aaab aabb aacc abab abbb abcc acbc accb acdd adcd addc bbbb bbcc bcdd bdcd bddc")
LOW=(2,1,1)
EXCLUDED=(929,933,3265,3273,17953,18341,18753,19913)


@cache
def source(p):
    ww=WEIGHTS[p]
    w=(ww[0],)+ww
    allowed=[r for r in quadratic_characters(LOW,4,ww) if koszul_positive(LOW,4,ww,r)]
    assert len(allowed)==1
    ranks=allowed[0]
    oo=supported_orbits(LOW,4,ww,ranks)
    assert ["".join("abcd"[j] for j in o[2][0][0]) for o in oo]==WORDS[p].split()
    coeff={word:(i,ph//2) for i,o in enumerate(oo) for word,ph in o[2]}
    mats={}
    for h,_ in ranks:
        rr=[q for q in product(range(4),repeat=2) if sum(w[i] for i in q)%4==h]
        cc=[q for q in product(range(4),repeat=2) if sum(w[i] for i in q)%4==-h%4]
        mats[h]=(rr,cc,{(i,j):coeff[a+b] for i,a in enumerate(rr) for j,b in enumerate(cc) if a+b in coeff})
    return ranks,oo,mats


def masks(p):
    ranks,oo,mats=source(p)
    degrees={}
    for i,o in enumerate(oo):
        degrees[o[0]]=degrees.get(o[0],0)|(1<<i)
    one=next((h for h,d in ranks if d==1),None)
    choices=range(1,1<<len(oo)) if one is None else rectangle_masks(*mats[one],len(oo))
    lifted={h:(rr,cc,{pos:(i,2*ph) for pos,(i,ph) in en.items()}) for h,(rr,cc,en) in mats.items()}
    tests=prepared_minors(ranks,lifted)
    groups=vector_pairs(oo)
    names=WORDS[p].split()
    good=[]
    for mask in choices:
        ds=[d for d,bits in degrees.items() if bits&mask]
        if fmpz_mat(ds).rank()!=fmpz_mat(ds+[LOW]).rank():
            continue
        if p==1:
            pure={i for i,o in enumerate(oo) if o[0][0]==4 and mask>>i&1}
            if pure not in ({0},{1}):
                continue
        else:
            mark=next((pair for pair in groups if any(mask>>j&1 for j in pair)),None)
            if mark and (not mask>>mark[0]&1 or mask>>mark[1]&1):
                continue
            if mark:
                double="cc" if p==4 else "dd"
                if mask>>names.index("bb"+double)&1 and mask>>names.index("ab"+double)&1:
                    continue
        if not graph_obstructions(mask,ranks,mats) and torus_conditions(mask,tests,len(oo)):
            good.append(mask)
    assert tuple(sorted(good))==MASKS[p]


def normalized(p,m):
    oo=source(p)[1]
    ii=[i for i in range(len(oo)) if m>>i&1]
    ds=[tuple(o[2][0][0].count(j) for j in range(4)) for o in oo]
    bs=[]
    for i in ii:
        if fmpz_mat([ds[j] for j in bs+[i]]).rank()>len(bs):
            bs.append(i)
    return ii,bs


def phase(p,m):
    ranks,oo,mats=source(p)
    ii,bs=normalized(p,m)
    vs={i:"v"+str(i) for i in ii if i not in bs}
    c=lambda i:vs.get(i,"1")
    ls=["ring R=(0,u),("+",".join([*vs.values(),"sat"])+"),dp;","minpoly=u^2+1;"]
    eq=[]
    for h,d in ranks:
        rr,cc,en=mats[h]
        mat=f"M{h}"
        ls.append(f"matrix {mat}[{len(rr)}][{len(cc)}];")
        for (a,b),(i,ph) in en.items():
            if i in ii:
                ls.append(f"{mat}[{a+1},{b+1}]=u^{ph}*{c(i)};")
        if min(len(rr),len(cc))>d:
            eq.append(f"minor({mat},{d+1})")
    sat="sat*"+"*".join(vs.values())+"-1"
    ls.append("ideal E="+",".join([*eq,sat])+";ideal G=std(E);")
    if m==20461:
        ls.append('if (reduce(1,G)==0){print("DONE");}')
    elif (p in (2,3) and m==2047) or (p==4 and m not in (4064,4066)):
        v=c(4)+"-u*"+c(10) if p in (2,3) else c(6)+"+"+c(8)
        ls += ["ideal L=E,"+v+";",'if (reduce(1,std(L))==0){print("DONE");}']
    elif p!=1:
        a,b,d,r=((10,8,9,7) if p==0 else (8,7,11,10) if p==4 else (10,8,9,6))
        conditions=[c(a)+"-1",c(b)+"-"+c(d),c(d)+"-"+c(r)+"^2",c(r)+"^4-1"]
        ls+=["ideal P="+",".join([sat,*conditions])+";ideal B=std(P);",
             'if (size(reduce(P,G))==0 && size(reduce(E,B))==0){print("DONE");}']
    else:
        conditions=pure_quartic_equations(m,c)
        ls+=["ideal P="+",".join([sat,*conditions])+";ideal B=std(P);",
             'if (size(reduce(P,G))==0 && size(reduce(E,B))==0){print("DONE");}']
    singular_reduction(ls,"DONE")


def pure_quartic_equations(m,c):
    if m in (929,933,17953):
        return [c(9)+"+1"]
    if m in (3265,3273,18753):
        return [c(11)+"+1"]
    if m==18341:
        return ["v9+1","2*v8+(u-1)*v14","2*v7-(u+1)*v10"]
    if m==19913:
        return ["v11+1","2*v10+(u+1)*v14","2*v7+(u-1)*v8"]
    common=["v9+1","v6+v11","v8*v10-v11"]
    if m in (3949,4077):
        common.append("v3+v11")
        common.append("v8+u*v10" if m==3949 else "2*v7+(u-1)*v8-(u+1)*v10")
    return common


def actual_rows(p,point,F,u,alphabet="abcd"):
    ranks,oo,mats=source(p)
    out=[]
    for h,d in ranks:
        rr,cc,en=mats[h]
        matrix=[[F.convert(point.get(en[i,j][0],0))*u**en[i,j][1] if (i,j) in en else F.zero
                 for j in range(len(cc))] for i in range(len(rr))]
        dm=DomainMatrix(matrix,(len(rr),len(cc)),F)
        pivot=dm.transpose().rref()[1]
        assert len(pivot)==d
        for i in pivot:
            out.append([("abcd".index(alphabet[a]),"abcd".index(alphabet[b]),z)
                        for (a,b),z in zip(cc,matrix[i]) if z])
    return out


def test_span(native,expected,F):
    rr=[[sum((q for i,j,q in row if (i,j)==p),F.zero) for p in product(range(4),repeat=2)] for row in native]
    rr.extend([[F.convert(row.get(a+b,0)) for a,b in product("abcd",repeat=2)] for row in expected])
    assert DomainMatrix(rr,(12,16),F).rank()==6


def check_regular_relations():
    F=S.QQ.algebraic_field(S.CRootOf(S.Symbol("u")**2+1,0))
    u=F.unit
    for p in (0,2,3,4):
        alphabet="abdc" if p==4 else "abcd"
        labels=["".join(alphabet[j] for j in o[2][0][0]) for o in source(p)[1]]
        alpha,beta=(u**WEIGHTS[p][0],u**(WEIGHTS[p][2] if p==4 else WEIGHTS[p][1]))
        for rho in (F.one,u,-F.one,-u):
            for eps in ((0,1) if p in (0,4) else (0,)):
                values={"abbb":1,"abdd":1,"accd":1,"adcc":rho**2,"adbd":rho**2,
                        "acdc":rho,"addb":1,"aaab":eps}
                native=actual_rows(p,{i:values.get(word,0) for i,word in enumerate(labels)},F,u,alphabet)
                expected=[{"aa":eps,"bb":1,"dd":1},{"bd":1,"cc":1,"db":rho**2},{"cd":1,"dc":rho},
                          {"ab":1,"ba":-alpha},{"ad":1,"da":alpha*rho**2},{"ac":1,"ca":-beta*rho}]
                test_span(native,expected,F)


def pure_quartic_checks():
    x,y=S.symbols("x y")
    F=S.QQ_I.frac_field(x,y)
    X,Y=F.gens
    u=F.convert(S.I)
    for m in EXCLUDED+(3937,):
        _,bs=normalized(1,m)
        di={j:F.one for j in bs}
        if m in (929,933):
            di.update({9:-1,8:X,7:Y if m==933 else 1})
        elif m in (3265,3273):
            di.update({11:-1,10:X,7:Y if m==3273 else 1})
        elif m==17953:
            di.update({9:-1,10:X})
        elif m==18753:
            di.update({11:-1,8:X})
        elif m==18341:
            di.update({9:-1,14:Y,8:(1-u)*Y/2,10:X,7:(1+u)*X/2})
        elif m==19913:
            di.update({11:-1,14:Y,10:-(1+u)*Y/2,8:X,7:(1-u)*X/2})
        else:
            di.update({9:-1,8:Y,10:X,11:X*Y,6:-X*Y})
        rows=actual_rows(1,di,F,u)
        if m in EXCLUDED:
            # Use every native row, so a specialized change of pivot cannot increase this rank.
            rnk,oo,mats=source(1)
            allrows=[]
            for h,_ in rnk:
                rr,cc,en=mats[h]
                for i in range(len(rr)):
                    row=[(a,b,F.convert(di.get(en[i,j][0],0))*u**en[i,j][1]) for j,(a,b) in enumerate(cc) if (i,j) in en]
                    allrows.append([(a,b,z) for a,b,z in row if z])
            assert exact_hilbert_from_coefficients(allrows,F,3)[0][-1]==21
        else:
            expected=[{"ad":1,"da":1/X},{"bd":1,"db":-1/Y},{"aa":1,"cd":-1,"dc":X*Y},
                      {"ab":1,"ba":u},{"ac":1,"ca":X},{"bc":1,"cb":Y}]
            test_span(rows,expected,F)
            # The original contraction rows stay independent on the entire torus.
            words = ["ad", "bd", "aa", "ab", "ac", "bc"]
            minor = [[sum((value for a,b,value in row if "abcd"[a]+"abcd"[b]==word), F.zero)
                      for word in words] for row in rows]
            assert DomainMatrix(minor, (6, 6), F).det() == X**2*Y**2


def binary_pure():
    oo=source(1)[1]
    # Project the first two positions to det(U), symmetrize the last two.
    for index,middle in ((0,0),(1,1),(4,2)):
        term=[0,0,0]
        for word,phase in oo[index][2]:
            if word[0]!=word[1]:
                term[word[2]+word[3]]+=(1 if word[0]<word[1] else -1)*S.I**(phase//2)
        assert term[middle]!=0 and sum(v!=0 for v in term)==1


if __name__=="__main__":
    for p in range(5):
        masks(p)
        for m in MASKS[p]:
            phase(p,m)
    binary_pure()
    check_regular_relations()
    pure_quartic_checks()
    print("PASS: all ten repeated-plane order-four reference spectra, including every pure-quartic boundary")
