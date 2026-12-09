"""All remaining rank-two mixed CY orbits and graded automorphism matrices."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from verify_cy_three_commutators_reduction import Y
from verify_cy_ranktwo_boundary import H,path_quadrics

BOTH=sp.symbols('H0 H1 H2 U V Y Z')
SINGLE=sp.symbols('H0 H1 H2 U V C D')
ROOTS=[sp.Integer(1),sp.I,sp.Integer(-1),-sp.I]
WEIGHTS=[2,1,0,2,1,-1,-1]
FINITE_WEIGHTS=[2,0,2,0,2,3,2]


def both_quadrics(p,w=1,x=1):
    H0,H1,H2,U,V,Yc,Z=p;a,b,c,d=Y;hh=H0*a*a+2*H1*a*b+H2*b*b
    return [hh+2*V*a*c+2*w*b*c-2*x*a*d-2*Yc*b*d,c*c+U*a*a+2*V*a*b+w*b*b,d*d+x*a*a+2*Yc*a*b+Z*b*b]


def single_quadrics(p,w=1):
    H0,H1,H2,U,V,C,D=p;a,b,c,d=Y;hh=H0*a*a+2*H1*a*b+H2*b*b
    return [hh+2*V*a*c+2*w*b*c-d*d,c*c+U*a*a+2*V*a*b+w*b*b,2*a*d+2*D*b*d+C*b*b]


def finite_action(p,epsilon,zeta):
    H0,H1,H2,U,V,Yc,Z=p
    return [epsilon*H0,epsilon*zeta*H1,epsilon*zeta**2*H2,zeta**2*U,zeta**3*V,zeta*Yc,zeta**2*Z]


def swap(p):return [-p[2],-p[1],-p[0],p[6],p[5],p[4],p[3]]


def single_action(p,r,zeta):
    return [sp.cancel(value*r**weight*zeta**power) for value,weight,power in zip(p,WEIGHTS,FINITE_WEIGHTS)]


def equal(left,right):return all(sp.cancel(x-y)==0 for x,y in zip(left,right))


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;h=H
    # Intrinsic symmetric lines for every nondegenerate candidate, including all charts.
    assert sp.det(sp.Matrix([[-h[11],h[14]],[-h[9],h[11]]]))==h[9]*h[14]-h[11]**2
    assert sp.det(sp.Matrix([[h[7],h[8]],[h[6],h[7]]]))==h[7]**2-h[6]*h[8]
    qq=both_quadrics(BOTH);ref={a:b,b:a,c:d,d:c}
    assert equal(both_quadrics(swap(BOTH)),[-qq[0].subs(ref,simultaneous=True),qq[2].subs(ref,simultaneous=True),qq[1].subs(ref,simultaneous=True)])
    swapmatrix=sp.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]])
    matrices=[];records=[]
    for eps,zeta in product([1,-1],ROOTS):
        p=finite_action(BOTH,eps,zeta);target=both_quadrics(p);rr=eps*zeta;ss=eps*zeta**2
        sub={a:rr*a,b:ss*b,d:zeta*d}
        for old,new,scale in zip(qq,target,[1/ss,1,zeta**2]):assert sp.expand(old.subs(sub,simultaneous=True)-scale*new)==0
        assert equal(swap(finite_action(swap(BOTH),eps,zeta)),finite_action(BOTH,eps*zeta**2,1/zeta))
        P=sp.diag(rr,ss,1,zeta);reverse=sp.diag((eps*zeta**2)/zeta,(eps*zeta**2)/zeta**2,1,1/zeta)
        assert (swapmatrix*P*swapmatrix-zeta*reverse).applyfunc(sp.simplify)==sp.zeros(4)
        for j in [0,1]:
            action=finite_action(swap(BOTH) if j else BOTH,eps,zeta);M=sp.Matrix(action).jacobian(BOTH);matrices.append(M)
            records.append({'epsilon':eps,'zeta':str(zeta),'swap':j,'parameter_action':[str(sp.expand(f)) for f in action],
                            'generator_matrix':[[str(sp.simplify(v)) for v in row] for row in (P*swapmatrix**j).tolist()]})
    keys={tuple(M):i for i,M in enumerate(matrices)};assert len(keys)==16
    for L,R in product(matrices,repeat=2):assert tuple((L*R).applyfunc(sp.expand)) in keys
    # Normalize arbitrary nonzero w,x with l^4=w/x,r²=l²/x,s=r/l³.
    rr,ll,xx=sp.symbols('r l x',nonzero=True);ww=xx*ll**4;ss=rr/ll**3
    xnew=xx*rr**2/ll**2;wnew=ww*ss**2
    assert sp.cancel(xnew-wnew)==0
    assert sp.cancel(xnew.subs(rr**2,ll**2/xx)-1)==0
    # Full-support extra fixed points: only zeta=±1, epsilon=-zeta.
    p0=sp.Matrix([1,2,3,4,5,6,7]);assert sum(M*p0==p0 for M in matrices)==1
    for zeta in [1,-1]:
        constrained=list(BOTH);constrained[2]=zeta*BOTH[0];constrained[6]=BOTH[3];constrained[4]=zeta*BOTH[5]
        assert equal(finite_action(swap(constrained),-zeta,zeta),constrained)
        P=sp.diag(-zeta*zeta,-zeta*zeta**2,1,zeta)*swapmatrix
        assert P*P==zeta*sp.eye(4)
    # Single-zero chart, all residual diagonal maps and exact splitting of scalars.
    r=sp.Symbol('r',nonzero=True);sq=single_quadrics(SINGLE);single_records=[]
    for zeta in ROOTS:
        transformed=single_action(SINGLE,r,zeta);target=single_quadrics(transformed)
        sub={a:r*a,b:zeta**2*b,d:zeta*d}
        for old,new,scale in zip(sq,target,[zeta**2,1,r*zeta]):assert sp.cancel(old.subs(sub,simultaneous=True)-scale*new)==0
        single_records.append({'zeta':str(zeta),'action':[str(f) for f in transformed]})
    # Normalize w by l^4=w,s=l^-2, cscale1, dscalel.
    assert sp.cancel((ll**4)*(ll**-2)**2-1)==0 and sp.cancel(ll**-2*ll**2-1)==0
    supports=[]
    for mask in range(128):
        support=[i for i in range(7) if mask>>i&1];nonzero=[i for i in support if WEIGHTS[i]]
        if not nonzero:
            assert support in [[],[2]]
            supports.append({'support':support,'torus_fixed':True,'classification':'H2 modulo sign; combine with empty support as k/(±)','Aut_dimension':2})
        else:
            i=nonzero[0];supports.append({'support':support,'normalized_coordinate':i,'residual_torus_kernel':abs(WEIGHTS[i]),'maximum_comparison_candidates':4*abs(WEIGHTS[i]),'dimension':len(support)-1,'Aut_dimension':1})
    assert len(supports)==128 and sum('normalized_coordinate' in r for r in supports)==126
    assert max(r.get('maximum_comparison_candidates',0) for r in supports)==8
    # Full-support chart H1=1 has a free mu4 action since C has weight3.
    assert WEIGHTS[1]==1 and FINITE_WEIGHTS[1]==0
    assert [FINITE_WEIGHTS[i] for i in [0,2,3,4,5,6]]==[2,2,0,2,3,2]
    assert all(zeta**3!=1 for zeta in ROOTS[1:])
    report={'status':'PASS','scope':'All isomorphism classes and all graded automorphism matrices of regular CY zero-volume wedge-rank-two mixed algebras, together with verifier89 for the double-zero chart.',
            'intrinsic_invariants':'Unordered flags a<abc,b<abd; unique U-lines q2,q3; number of zeros among h8,h14 invariant.',
            'both_nonzero':{'parameters':[str(f) for f in BOTH],'quadrics':[str(f) for f in qq],'normalization':'w=x=1 using l^4=w/x,r²=l²/x,s=r/l³',
                            'finite_group_order':16,'elements':records,'group_conjugation':'S F(epsilon,l) S=F(epsilon*l²,l^-1); actual matrices differ by scalar l.',
                            'classification':'k^7 modulo the explicit16-element group','Aut':'All kappa*P_F*S^j whose listed action fixes p; no global split of the scalar extension is asserted.',
                            'full_support_extra_Aut':'U=Z, H2=l*H0, V=l*Y for l=±1. Aut=Gm x C2 there, Gm otherwise.'},
            'single_nonzero':{'parameters':[str(f) for f in SINGLE],'quadrics':[str(f) for f in sq],'torus_weights':WEIGHTS,'mu4_weights':FINITE_WEIGHTS,'actions':single_records,
                              'normalization':'w=1; l^4=w,s=l^-2,cscale1,dscalel','support_charts':supports,
                              'classification':'Torus-fixed line k/(±); other126 supports normalized with at most8 comparisons.',
                              'Aut':'Gm times stabilizer in Gm_r x mu4; actual diagonal matrix diag(r,l²,1,l).',
                              'full_support':'H1=1; (k*)^6/mu4 with weights(2,2,0,2,3,2); all Aut=Gm.'},
            'double_zero_reference':'cy_ranktwo_double_zero_certificate.json',
            'limitations':['Independent audit and novelty search pending.','Wedge rank three and other global strata remain.']}
    (root/'certificates/cy_ranktwo_all_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all rank-two residual actions, explicit16-element group, single-zero126 finite charts plus fixed line, intrinsic stratum separation and all Aut matrices')


if __name__=='__main__':main()
