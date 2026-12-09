"""Actual unit/minor gate for the new positive C4 frame (old determinant zero).
Uses the separately replayed exact S(17,5) certificate, not a global Q4 bound.
"""
import itertools
from flint import nmod_mat,nmod_mpoly_ctx
from first_I_reflected_regular_points import archive
from first_I_double_cubic_generic_exclusion import Division
from first_I_degree4_rank_syzygies import minor_record


def gate(pt,C):
    p=pt.p;fixed=archive('certificates/first_I_C4_selected_positive_quartic_pair.json.gz');assert fixed['pair']==[17,5]and fixed['all66_standard_coefficients_exact']
    if not hasattr(C,'specific_frame_engine'):C.specific_frame_engine=Division(C.candidate)
    E=C.specific_frame_engine
    for q in E.G:
        for c in q.values():pt.fraction(c.encode(),'all41_actual_coefficient_denominators')
    rows=[[pt.fraction(c,'actual_old_C_denominator')for c in rec['quartic_coefficients']]for rec in C.literal['completed_relations']]
    for rec in C.literal['completed_relations']:
        for j,shift,c in rec['lower_generator_coefficients']:pt.fraction(c,'old_positive_lower_denominator')
    inventory=archive('research_inputs/first_I_A0_scalar_factors.json');values=[pt.nonzero(q['polynomial'],'all19_source_factors')for q in inventory['factors']]
    new=[]
    for c in fixed['four_RREF_coefficients']:
        a=pt.scalar(c['core'])
        for v,e in zip(values,c['valuations']):a=a*pow(v,e,p)%p
        new.append(a)
    rank=int(nmod_mat(rows,p).rank());assert rank==3 and not int(nmod_mat(rows,p).det()),'this gate only applies on the actual C4 pole'
    chosen=[];r=0
    for i,row in enumerate(rows):
        rr=int(nmod_mat([rows[j]for j in chosen]+[row],p).rank())
        if rr>r:chosen.append(i);r=rr
    determinant=int(nmod_mat([rows[i]for i in chosen]+[new],p).det());assert determinant,'new positive specific frame determinant must be a field unit'
    variables=tuple('w'+str(i)for i in range(9));ctx=nmod_mpoly_ctx.get(variables,p);w=ctx.gens();Q=[pt.poly(s,variables)for s in C.model['quadrics']];minors=[]
    for d,columns in [(2,Q),(3,[q*v for q in Q for v in w])]:
        mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),d)];M=nmod_mat([[int(q.to_dict().get(m,0))for q in columns]for m in mons],p);minors.append(minor_record(M,p))
    assert [m['rank']for m in minors]==[15,117]
    D=pt.nonzero(C.a0w['common_denominator'],'actual_original_Pf_D')
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');assert not pt.scalar(atlas['finite_residual_factored_polynomial'][27])
    return {'status':'NEW_POSITIVE_SPECIFIC433_FRAME_UNIT_ON_C4','old_C4_rank':rank,'selected_old_positive_rows':chosen,'new_positive_S_pair':[17,5],'new_frame_determinant':determinant,'actual_original_Pf_D':D,'actual_Q2_Q3_minors':minors}
