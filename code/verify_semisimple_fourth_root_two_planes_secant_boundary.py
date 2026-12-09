"""All diagonal-secant rank equations, closed boundary successes and eighth-root exclusions."""
import sympy as S
from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import X
from semisimple_fourth_root_two_planes_mixed_rank import z
from verify_semisimple_fourth_root_two_planes_mixed_reduction import native,rank_equations,relations
from verify_semisimple_eighth_root_isolated_filtrations import check_filtration

I=S.I
NAMES=tuple(X[j] for j in (0,1,6,29,30,31))


def cover():
    parts=["c1,c30,2*c6*c31+i*z^2+i*iv^2,c0*c29-c6*c31"]
    for e in (1,-1):
        delta="(c1^2-2*c0*c6)"
        parts.append(f"z^2-({e}),{delta}*c31-2*i*({e})*c0,{delta}*c30-2*i*c1,{delta}*c29-2*i*({e})*c6,"
                     f"c1*c30-2*({e})*c6*c31-2*i")
    cmd=rank_equations(0,0)
    for j,part in enumerate(parts):
        cmd.append(f"ideal P{j}=z*iv-1,{part};")
    cmd+=["ideal J=intersect(intersect(P0,P1),P2);int j;int ok=1;for(j=1;j<=size(J);j++){if(reduce(J[j]^4,G)!=0){ok=0;}}",
          'if(ok && size(reduce(E,std(P0)))==0 && size(reduce(E,std(P1)))==0 && size(reduce(E,std(P2)))==0){print("EXHAUSTED");}']
    singular_reduction(cmd,"EXHAUSTED")


def eighth_roots():
    h=S.sqrt(2)*(1+I)/2
    k=S.QQ.algebraic_field(h)
    for value in (h,I*h):
        for j,l in ((0,2),(3,5),(0,5),(2,3)):
            vals={v:0 for v in NAMES}
            vals.update({NAMES[j]:1,NAMES[l]:1,z:value})
            degree=5 if value==I*h and j in (0,2) and l in (5,3) else 3
            assert native(0,0,vals,k,degree)[-1]==(60 if degree==5 else 22)


def special_axes():
    full=((15,14,0,15),(14,10,2,7),(10,8,1,5),(8,0,3,1),(1,0,0,8),(5,1,2,10),(7,5,1,14))
    single=((15,13,1,15),(13,9,2,11),(9,8,0,9),(8,0,3,1),(1,0,0,8),(11,9,1,13))
    for value in (1,-1):
        sub={z:value}
        for vals,table in (((0,1,0,0,2*I,0),full),((0,1,1,2*I,2*I,0),single)):
            sub.update(dict(zip(NAMES,vals)))
            check_filtration(relations(0,0,sub,S.QQ_I),S.QQ_I,table)
        sub.update(dict(zip(NAMES,(1,0,1,-I,0,-I))))
        assert native(0,0,sub,S.QQ_I,4)==[1,4,10,20,36]


if __name__=="__main__":
    cover()
    eighth_roots()
    special_axes()
    print("PASS: diagonal-secant full rank scheme, eighth-root exclusions, four isolated fourth-root regular classes")
