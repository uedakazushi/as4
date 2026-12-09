"""Exact u->1/u fixes the marked quartic/tensor and swaps the two nils.

This is a coefficient-cover reduction, not a new all-closed AS theorem.
No generator twist is involved; h and t=u+1/u stay fixed.
"""
import json,signal,time
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_cubic_tensor import Element
from first_I_diagonal_remaining_rational_nil_quartic_tensor import construct
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,u,n,t,Y,v,C,R,W,previous=construct();signal.alarm(120)
    def sigma(c):
        d=max(int(p.degrees()[1])for p in[c.real,c.imag,c.den]if p)
        def reverse(p):return B.context.from_dict({(int(m[0]),d-int(m[1])):a for m,a in p.to_dict().items()})
        return B(GaussianMultivariateFraction(B.native,reverse(c.real),reverse(c.imag),reverse(c.den)))
    def lifted(c):return Element(E,[sigma(x)for x in c.values])
    assert sigma(h)==h and sigma(u)==1/u and sigma(n)==n and sigma(t)==t;assert all(sigma(c)==c for c in E.q);count=0
    for row in[Y,v]+C+R+W:
        for c in row:assert lifted(c)==c;count+=1
    up=[E.zero,E.one,E(-1/u),E.zero];um=[E.zero,E.one,E(-u),E.zero];ep=[E.one,E.zero,E(h-n),E(u/h)];em=[E.one,E.zero,E(h-n),E(1/(u*h))];assert list(map(lifted,up))==um and list(map(lifted,ep))==em;assert all(sigma(sigma(x))==x for x in [h,u,n,t]+list(E.q))
    report={'status':'EXACT_RATIONAL_NIL_COEFFICIENT_INVOLUTION_FIXES_H_T_QUARTIC_AND_ORIGINAL_TENSOR_AND_SWAPS_BOTH_NIL_PARENTS_ONLY_NO_AS_CLAIM','fixed_actual_quartic_element_count':count,'all_monic_quartic_coefficients_fixed':True,'both_nil_and_parent_swaps_exact':True,'logic':'u->u^-1 fixes the actual algebra parameters and h,not just their isomorphism class.It induces a semilinear involution of the same quartic algebra with k fixed.A positive plus-nil chart family covering the whole (h,u) base automatically supplies the minus-nil family by this involution.','remaining_obligations':'All required colon/rank/pairing/point-map norms and a genuine two-variable closed cover are still needed;gcd1 alone does not prove a unit ideal.','accepted_parameter_degrees':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_involution.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'elements',count,'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
