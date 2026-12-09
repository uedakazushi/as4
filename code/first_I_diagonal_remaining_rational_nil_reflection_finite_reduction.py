"""Exact reflection-coprimality giving a finite possible AS residue.

This is a conditional structural reduction until the global rank-ratio
lemma is adopted. Scalar formulas1600/250000bits,120s/600s/2GiB.
"""
import json,time,signal,resource
from flint import fmpq_mpoly
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);h,u=sp.symbols('h u');K=ScalarField(h,u);data=json.loads((ROOT/'work/first_I_diagonal_remaining_rational_nil_global_norm_ratios.json').read_text());A=fmpq_mpoly(data['nil_only_additional_support_A46'],K.context)
    def checked(p):K.bound(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one));return p
    def reflection(p,j):
        d=int(p.degrees()[j]);return checked(K.context.from_dict({tuple(d-m[k]if k==j else m[k]for k in range(2)):c for m,c in p.to_dict().items()}))
    Au=reflection(A,1);Ah=reflection(A,0);Ahu=reflection(Au,0);cross=[]
    for a in[A,Au]:
        row=[]
        for b in[Ah,Ahu]:g=a.gcd(b);assert g.total_degree()==0;row.append(str(g))
        cross.append(row)
    D=checked(A*Au);Dh=reflection(D,0);g=D.gcd(Dh);assert g.total_degree()==0 and D.degrees()==(92,96)and Dh.degrees()==(92,96);report={'status':'EXACT_REFLECTION_COPRIMALITY_CONDITIONAL_FINITE_AS_RESIDUE_REDUCTION','A46':str(A),'u_reciprocal_A46':str(Au),'D':str(D),'h_reciprocal_D':str(Dh),'D_and_reflection_bidegrees':[92,96],'four_cross_gcds':cross,'full_gcd':str(g),'P1xP1_intersection_bound':17664,'image_to_original_coefficients':'n=h+1+h^-1,t=u+u^-1;the image of D=Dh=0 is a finite set of at most17664 geometric coefficient pairs. Both h choices failing the nil norm open forces membership. The retained actual J identifies the two marker covers.','conditional_on':'Global homogeneous norm-ratio AS sufficiency away from D=0; this helper alone does not prove AS.','scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_reflection_finite_reduction.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
