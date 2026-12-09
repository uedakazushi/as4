"""Exact small original tau-gcd handles dropped highest tau coefficients.
No Sylvester leading coefficient is inverted; original equations replayed.
"""
import math,time
from flint import fmpz_poly,fmpq_poly,fmpq,nmod_poly,fmpq_mpoly
from first_I_reflected_regular_points import Point
from first_I_pencil_boundary_field import Field
from first_I_intrinsic_cubic_kernel import witness


def replay(H,R,q,C,deadline,frame_gate):
    assert q['degree']<=2;cp=q['monic_common_tau_polynomial'];assert len(cp)==2 and cp[1]==['1']
    tau=-fmpq_poly([fmpq(c)for c in cp[0]]);D=math.lcm(*(int(c.denominator)for c in tau.coeffs()));A=fmpz_poly([int(c*D)for c in tau.coeffs()]);B=fmpz_poly([D]);g=fmpz_poly(q['field_polynomial']);record={'field_polynomial':q['field_polynomial'],'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':[D]};F=Field(record)
    def value(P,L):
        text=str(P);poly=fmpq_mpoly(text,L.qc);degree=max((e[1]for e in poly.to_dict()),default=0);values=L.homogeneous(text,degree);assert len(values)==1;return values[0]
    assert not value(H,F)and not value(R,F)
    wrong=dict(record,tau_numerator=list(map(int,(A+B).coeffs())));W=Field(wrong);assert value(H,W)or value(R,W),'actual original wrong-tau control must fail'
    failures=[];found=None
    for p in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
        assert time.monotonic()<deadline
        if not D%p:continue
        for k,_ in nmod_poly(g.coeffs(),p).roots():
            k=int(k)
            if not k:continue
            t=int(A(k))*pow(D,-1,p)%p;pt=Point(k,t,p);op=Point(pow(k,-1,p),t,p)
            bad=[s for s in C.units if not pt.scalar(s)]+[s for s in C.S21 if not op.scalar(s)]
            if bad:failures.append({'prime':p,'k':k,'tau':t,'zero_actual_units':bad});continue
            try:
                lower=witness(pt,C.geom);assert lower['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES',lower
                a0=frame_gate(pt,C)
            except AssertionError as ex:failures.append({'prime':p,'k':k,'tau':t,'gate_error':str(ex)[:1000]});continue
            found={'prime':p,'k':k,'tau':t,'intrinsic_cubic_lower_bounds':lower,'A0_gates':a0};C.points.append(pt);break
        if found:break
    if found is None:return {'status':'UNRESOLVED_ACTUAL_SMALL_FIBRE_GATES','record':record,'failures':failures}
    return {'status':'ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS','field_polynomial':q['field_polynomial'],'degree':q['degree'],'tau_numerator':record['tau_numerator'],'tau_denominator':record['tau_denominator'],'exact_original_tau_gcd':q,'both_actual_original_equations_exact_zero':True,'actual_original_wrong_tau_rejected':True,'highest_tau_coefficient_not_inverted':True,'witness':found}
