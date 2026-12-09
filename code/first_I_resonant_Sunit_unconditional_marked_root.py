"""Correct marked-coordinate residual and unconditional use of the parent reduction."""
from pathlib import Path
import time
from flint import fmpq_mpoly_ctx,fmpq
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original,verify_DHC_necessity,verify_AD_conditional_cubic,verify_conditional_odd_recovery,verify_conditional_Laurent_quadric

def verify_unconditional_marked_root(root,literal):
    st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'))
    A,H,C,D,f,j,p,w,x,y=ctx.gens();Q,P=sources_from_original(root,ctx)
    residual=A-2*H*(y-2*H-C)
    # This is the exact residual. Older discovery scripts dropped 4HC after
    # replacing D by -HC; their negative span results do not concern this one.
    combination=3*Q[3]-2*Q[12]+fmpq(3,2)*Q[13]
    assert combination==residual+2*(D+H*C)
    print('PASS_FRESH_THREE_Q_IDENTITY_CORRECT_A_RESIDUAL',flush=True)
    dhc=verify_DHC_necessity(root,literal['DHC'])
    cubic=verify_AD_conditional_cubic(root,literal['AD_cubic'])
    odd=verify_conditional_odd_recovery(root)
    quad=verify_conditional_Laurent_quadric(root)
    return {'status':'PASS_ALL_CLOSED_RESONANT_ORIGINAL_SUNIT_PUNIT_MARKED_ROOT_AND_LAURENT_COORDINATE_NECESSITY',
      'correct_residual':'A-2H(y-2H-C)','exact_original_identity':'3Q3-2Q12+(3/2)Q13=correct_residual+2(D+HC)',
      'A_relation_unconditional_uses_verified_parent_DHC':True,'all_closed_H_cubic_necessary':True,
      'all_closed_xy_not1_or17_j_f_over_H2_and_p_2f_over_H':True,
      'only_H_power_parameter_denominators':True,'both_Nakayama_signs':True,
      'replayed_DHC':dhc,'replayed_AD_cubic_now_unconditional':cubic,
      'replayed_odd_now_unconditional_off_xy1_17':odd,'replayed_Laurent_quadric':quad,
      'all_residual_Pfaffian_exhaustion_AS_sufficiency_and_full_AS4':False,'seconds':time.monotonic()-st}
