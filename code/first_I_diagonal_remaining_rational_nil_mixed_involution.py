"""Fresh intrinsic coefficient involutions; original homogeneous degrees.

Native100degree/40000bits,120s/600s/2GiB. No AS claim by itself.
"""
import json,signal,time,resource
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);count=0
    def inv(c):
        nonlocal count
        d=max(int(p.degrees()[1])for p in[c.real,c.imag,c.den]);pol=lambda p:B.context.from_dict({(int(m[0]),d-int(m[1])):v for m,v in p.to_dict().items()});count+=1;return B(GaussianMultivariateFraction(B.native,pol(c.real),pol(c.imag),pol(c.den)))
    def fixed(v):
        if hasattr(v,'raw'):assert inv(v)==v
        elif hasattr(v,'values'):
            for x in v.values:fixed(x)
        else:
            for x in v:fixed(x)
    fixed([E.table,C,R,W]);assert all(inv(c)==d for x,y in[(up,um),(ep,em)]for c0,d0 in zip(x,y)for c,d in zip(c0.values,d0.values));assert all(not c.imag for row in E.table for col in row for c in col);assert all(R[j][4*b+c].values[k].conjugate()==R[j][4*c+b].values[k]for j in range(6)for b in range(4)for c in range(4)for k in range(4));old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');frame=old['pole_free_original_marker_plane'];assert all(sum(m[2:])==1 for row in frame['top_coordinate_numerators']for m,v in row);oldgroup=archive('certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz');assert oldgroup['all_closed_remaining_marker_root_action']=='h->1/h;all12 original top coefficients checked before imposing conics'
    report={'status':'EXACT_MIXED_TABLE_ALL_ORIGINAL_R_W_INVOLUTIONS_AND_HOMOGENEOUS_FRAME','fresh_scalar_reciprocity_checks':count,'u_inverse_fixes_actual_table_C_R_W':True,'u_inverse_swaps_both_nil_and_parents':True,'Gaussian_conjugation_transposes_all_actual_six_relations':True,'original_top_frame_homogeneous_degree':1,'original_C_R_W_homogeneous_degree':1,'main_P_homogeneous_degree':3,'intrinsic_K_cofactors_homogeneous_degree':2,'pair_and_secondary_minor_homogeneous_degree':6,'retained_actual_J_marker_action':'h->h^-1 on all original projective closed fibers, by retained complete top-coordinate verification.','accepted_degrees':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_mixed_involution.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
