"""Check the tangent-pencil drop, its pure constraints and sample Klein grading."""

import sympy as sp

from verify_semisimple_direct345_mixed_rank_two_pencils import A, B, F, c, adjacent, cyclic_defects


def main():
    eye=sp.eye(4)
    e=eye[:,0].row_join(eye[:,1]+eye[:,2])
    e1=eye[:,0].row_join(eye[:,1]-eye[:,2])
    b=sp.symbols("b", nonzero=True)
    g=adjacent(e,e1,sp.Matrix([[0,b],[1/b,0]]))
    defects=cyclic_defects(g.T*F.adjugate()*g)
    assert 2*B**2 in defects
    assert g[3,:]==sp.zeros(1,4) and F[:,3].subs(B,0)==eye[:,0]
    r=sp.symbols("r")
    defect=F*sp.Matrix([0,b*b,1,r])
    assert sp.expand(defect[3]-B*(b*b-1))==0
    assert sp.expand(defect[1]+defect[2]-((c-1)*b*b-c-1))==0
    j=sp.Matrix([0,1,-1,0])
    z0=eye[:,0]
    p=sp.Matrix([A,c,c,B])
    s=sp.Matrix([0,1,1,0])
    d=sp.Matrix(4,1,sp.symbols("d:4"))
    eq=cyclic_defects(s*d.T+d*s.T)
    assert sp.linear_eq_to_matrix(list(eq),list(d))[0].nullspace()==[eye[:,0],eye[:,3]]
    for sign in (1,-1):
        assert g.subs(b,sign)==-sign*(z0*s.T+j*z0.T)
        centered=p.subs(c,0)
        dv=sp.Matrix([d[0],0,0,d[3]])
        blocks=[j*centered.T+centered*j.T,g.subs(b,sign),s*dv.T+dv*s.T]
        for block in blocks:
            for i in range(4):
                for h in range(4):
                    if block[i,h]!=0:
                        assert (i.bit_count()+h.bit_count())%2==1
    print("PASS full tangent rank drop: cyclic inverse, rank-three kernel, pure factor, centered Klein grading")


if __name__=="__main__":
    main()
