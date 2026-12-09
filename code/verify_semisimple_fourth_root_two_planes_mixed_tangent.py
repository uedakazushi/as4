"""Both tangent pencils and their two isolated actual regular algebras."""
import sympy as S
from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import X
from semisimple_fourth_root_two_planes_mixed_rank import z
from verify_semisimple_fourth_root_two_planes_mixed_reduction import native,rank_equations,relations
from verify_semisimple_eighth_root_isolated_filtrations import check_filtration

I=S.I
NAMES=tuple(X[j] for j in (0,1,6,29,30,31))


def cover():
    core=("c1^2-2*c0*c6,c30^2-2*c29*c31,c1*c30+2*c6*c31,c0*c30+c1*c31,"
          "c1*c29+c6*c30,c0*c29-c6*c31")
    parts=["z^2+1,c29,c30,c31","z^2+1,c0,c1,c6","z^2+1,"+core,
           "z^2-1,c29,c30,c1^2*c31-2*c0*c6*c31-2*c6",
           "z^2-1,c6,c1,c0*c30^2-2*c0*c29*c31-2*c29",
           "c29,c30,c31,c6","c29,c30,c6,c1","c29,c0,c1,c6"]
    cmds=rank_equations(1,0)
    for j,g in enumerate(parts):
        cmds.append(f"ideal P{j}=z*iv-1,{g};")
    cmds.append("ideal J=P0;")
    for j in range(1,len(parts)):
        cmds.append(f"J=intersect(J,P{j});")
    cmds+=["int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,G)!=0){ok=0;}}",
           'if(ok && '+' && '.join(f"size(reduce(E,std(P{j})))==0" for j in range(len(parts)))+'){print("EXHAUSTED");}']
    singular_reduction(cmds,"EXHAUSTED")


def generic_exclusions():
    a,b,c=S.symbols("a b c")
    samples=[]
    for sign in (1,-1):
        for side in ((a,b,c,0,0,0),(0,0,0,a,b,c)):
            samples.append((sign*I,side))
        samples.append((sign,((a*a-2*b/c)/(2*b),a,b,0,0,c)))
        samples.append((sign,(c,0,0,b,a,(a*a-2*b/c)/(2*b))))
    samples.extend([(z,(a,b,0,0,0,0)),(z,(a,0,0,0,0,b)),(z,(0,0,0,0,a,b))])
    for value,pure in samples:
        sub={z:value,**dict(zip(NAMES,pure))}
        field=S.QQ_I.frac_field(*sorted(set().union(*(S.sympify(s).free_symbols for s in sub.values())),key=str))
        assert native(1,0,sub,field,3)==[1,4,10,22]


def regular_points():
    table=((15,14,0,15),(14,12,1,14),(12,4,3,6),(4,0,2,2),(2,0,1,4),(6,4,1,12))
    for value in (I,-I):
        sub={z:value,**dict(zip(NAMES,(0,0,1,1,0,0)))}
        check_filtration(relations(1,0,sub,S.QQ_I),S.QQ_I,table)


if __name__=="__main__":
    cover()
    generic_exclusions()
    regular_points()
    print("PASS: full mixed tangent pencil: exactly two regular algebras, both with six exact Koszul colons")
