"""Swapped ordered factors on the final secant pencil, including all exceptional roots."""
import sympy as S
from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import X
from semisimple_fourth_root_two_planes_mixed_rank import z
from verify_semisimple_fourth_root_two_planes_mixed_reduction import native,rank_equations,relations
from verify_semisimple_eighth_root_isolated_filtrations import check_filtration

I=S.I
NAMES=tuple(X[j] for j in (0,1,6,29,30,31))


def components():
    cases=["z^4-1,c0,c6,c29,c31,c1*c30+2*i"]
    for pole,pairs in (("z^2-i",((0,2),(3,5),(2,3),(0,5))),
                       ("z^2+i",((0,2),(3,5),(0,3),(2,5)))):
        for free in pairs:
            cases.append(",".join([pole,*(str(x) for j,x in enumerate(NAMES) if j not in free)]))
    cmd=rank_equations(0,1)
    for j,case in enumerate(cases):
        cmd.append(f"ideal P{j}=z*iv-1,{case};")
    cmd.append("ideal J=P0;")
    for j in range(1,len(cases)):
        cmd.append(f"J=intersect(J,P{j});")
    cmd+=["int j;int ok=1;for(j=1;j<=size(J);j++){if(reduce(J[j]^4,G)!=0){ok=0;}}",
          'if(ok && '+' && '.join(f"size(reduce(E,std(P{j})))==0" for j in range(len(cases)))+'){print("EXHAUSTED");}']
    singular_reduction(cmd,"EXHAUSTED")


def poles():
    a=S.Symbol("v")
    h=S.sqrt(2)*(1+I)/2
    k=S.QQ.algebraic_field(h)
    for val,pairs in ((h,((0,2),(3,5),(2,3),(0,5))),(I*h,((0,2),(3,5),(0,3),(2,5)))):
        for i,j in pairs:
            line=(val==I*h and (i,j) in ((0,3),(2,5)))
            sub={v:0 for v in NAMES}
            sub.update({z:val,NAMES[i]:1,NAMES[j]:a if line else 1})
            field=k.frac_field(a) if line else k
            n=5 if line else 3
            assert native(0,1,sub,field,n)[-1]==(60 if line else 22)


def actual():
    sub={z:1,**dict(zip(NAMES,(0,1,0,0,-2*I,0)))}
    table=((15,14,0,15),(14,10,2,7),(10,8,1,5),(8,0,3,1),(1,0,0,8),(5,1,2,10),(7,5,1,14))
    check_filtration(relations(0,1,sub,S.QQ_I),S.QQ_I,table)


if __name__=="__main__":
    components()
    poles()
    actual()
    print("PASS: swapped secant correspondence: exactly one regular algebra, all eighth-root singular supports excluded")
