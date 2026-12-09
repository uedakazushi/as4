"""Exact f=0 constructed candidate branch on either rational F6 component.

This records the canceled coordinate formula and its n7 specialization;
it does not yet verify the original tensor or AS property.
"""
from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('u','r'));u,r=ctx.gens();mod=r*r-2;v=4*u+3+2*r*(u-1);a2=(v**3-5*u*v*v-4*v*v+6*u*u*v+6*u*v+10*u*u+11*u-v)%mod
assert not a2.compose(ctx.constant(1),r);cancel=a2//(u-1);assert cancel*(u-1)==a2;N=4*u;at=cancel.compose(ctx.constant(1),r);assert at and at.gcd(mod).is_constant();norm=(at*at.compose(u,-r))%mod;assert norm.is_constant()and norm
report={'status':'PASS_EXACT_RATIONAL_F_ZERO_BRANCH_AND_REGULAR_N7_SPECIALIZATION_ONLY','constant_field':'QQ(r),r^2=2; the other component is Gaussian-independent r conjugation','coefficient_invariants':'u=h^3,v=h^2*y=4*u+3+2*r*(u-1)','f':'0','s_numerator':str(N),'s_denominator':str(cancel),'generic_formula':'s=4*u/(a2/(u-1)),t=0; cancellation exact','denominator_at_h1_u1':str(at),'denominator_full_QQ_norm_at_u1':str(norm),'source_q2_s2':str(a2),'source_q2_s':'-4*u*(u-1)','original_tensor_Punit_AS_or_exhaustion_not_yet_verified':True,'seconds':time.monotonic()-st};Path('work/4859_tzero_symmetry_curve_fixed_candidate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);print(report['s_numerator'],report['s_denominator'],report['denominator_at_h1_u1'],report['denominator_full_QQ_norm_at_u1'])
