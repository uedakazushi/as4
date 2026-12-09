"""Zero mixed corner: all ten projective matrix pairs, one regular class."""
from itertools import combinations,product
import sympy as S
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import COEFFICIENTS,EVEN,ODD,K,MIXED,PURE,X
from semisimple_fourth_root_two_planes_mixed_rank import e1,e2,e3,e4,pfaffian,z
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from verify_semisimple_eighth_root_isolated_filtrations import check_filtration
from verify_x_full22 import exact_hilbert_from_coefficients

I=S.I
NAMES=tuple(X[j] for j in (0,1,6,29,30,31))
PAIRS=((e1+e4,e1+z*e4),(e1+e4,e1+e2+e4),(e1+e4,e1),(e1+e4,e2),
       (e1,e1+e4),(e2,e1+e4),(e1,e1),(e1,e2),(e1,e3),(e1,e4))


def source(slot):
    p,q=PAIRS[slot]
    c=p*q.T
    vals={v:0 for v in K.free_symbols}
    for lhs,v in zip(ODD[:4,4:],c):
        var,=lhs.free_symbols
        vals[var]=v/lhs.coeff(var)
    return EVEN.subs(vals),ODD.subs(vals),vals


def relations(slot,sub,field):
    f,m,_=source(slot)
    rel=[]
    for mat,words in ((f,PURE),(m,MIXED)):
        dm=DomainMatrix.from_Matrix(mat.subs(sub).applyfunc(S.expand)).convert_to(field)
        echelon,pivots=dm.rref()
        for row in echelon.to_list()[:len(pivots)]:
            rel.append([("abcd".index(w[0]),"abcd".index(w[1]),v) for w,v in zip(words,row) if v])
    assert len(rel)==6
    return rel


def covering(slot,parts):
    f=source(slot)[0]
    eq=[pfaffian(f.extract(j,j)) for j in combinations(range(8),6)]
    cmd=["ring R=(0,i),(c0,c1,c6,c29,c30,c31,z,iv),dp;minpoly=i^2+1;",
         "ideal E=z*iv-1,"+",".join(sing(term) for term in eq)+";ideal G=std(E);"]
    if not parts:
        return singular_reduction(cmd+['if(reduce(1,G)==0){print("EMPTY");}'],"EMPTY")
    for n,p in enumerate(parts):
        cmd.append(f"ideal P{n}=z*iv-1,{p};")
    cmd.append("ideal J=P0;")
    for n in range(1,len(parts)):
        cmd.append(f"J=intersect(J,P{n});")
    cmd+=["int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,G)!=0){ok=0;}}",
          'if(ok && '+' && '.join(f"size(reduce(E,std(P{n})))==0" for n in range(len(parts)))+'){print("EXHAUSTED");}']
    singular_reduction(cmd,"EXHAUSTED")


def other_slots():
    a,b,c=S.symbols("a b c")
    for slot in (2,3,4,5,9):
        if slot in (2,4):
            seq=[((a,b,0,0,0,0),23),((0,0,0,a,b,0),23)]
        elif slot in (3,5):
            seq=[((a,b,0,0,0,0),23),((a,0,0,0,0,b),22),((0,0,0,0,a,b),23)]
        else:
            seq=[((a,b,c,0,0,0),24),((0,0,0,a,b,c),24)]
        covering(slot,[",".join(str(v) for v,n in zip(NAMES,pure) if n==0) for pure,_ in seq])
        for pure,dim in seq:
            field=S.QQ_I.frac_field(*sorted(set(pure)-{0},key=str))
            rel=relations(slot,dict(zip(NAMES,pure)),field)
            assert exact_hilbert_from_coefficients(rel,field,3)[0]==[1,4,10,dim]


def single_class():
    covering(0,["z+1,c1,c30,2*c6*c31+i,2*c0*c29+i"])
    covering(1,[])
    vals={z:-1,**dict(zip(NAMES,(1,0,1,-I/2,0,-I/2)))}
    table=((15,14,0,15),(14,12,1,7),(12,8,2,3),(8,0,3,1),(1,0,0,8),(3,1,1,12),(7,3,2,14))
    check_filtration(relations(0,vals,S.QQ_I),S.QQ_I,table)
    _,_,fixed=source(0)
    w={word:S.expand(expr.subs(fixed).subs(vals)) for word,expr in COEFFICIENTS.items()}
    for letters,factors in (("abcd",(1,-1,I,-I)),("badc",(1,-I,1,I))):
        perm=dict(zip("abcd",letters))
        scale=dict(zip("abcd",factors))
        moved={"".join(perm[v] for v in word):v*S.prod(scale[ch] for ch in word) for word,v in w.items()}
        multiple=moved["aaab"]/w["aaab"]
        assert all(S.expand(moved[word]-multiple*w[word])==0 for word in w)


if __name__=="__main__":
    other_slots()
    single_class()
    print("PASS: zero upper mixed block, exactly one regular algebra and eight projective automorphisms")
