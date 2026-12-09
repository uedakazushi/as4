"""A regular positive LEFT433 frame,without evaluating pole-prone monicG4.
The generic specific-residual membership is the accepted FR4 dependency.
"""
from flint import nmod_mat,nmod_mpoly_ctx
import itertools
from first_I_double_cubic_generic_exclusion import Division
from first_I_graph_positive_quartic_basis import table
from first_I_degree4_rank_syzygies import minor_record


def gate(pt,C):
    p=pt.p
    if not hasattr(C,'left_frame_engine'):C.left_frame_engine=Division(C.candidate)
    E=C.left_frame_engine;G=[{m:pt.fraction(c.encode(),'actual_first37_normalized_denominator')for m,c in q.items()}for q in E.G[:37]]
    T=table(G,4,E.key);mons,where,steps=T;standard=[m for m,s in zip(mons,steps)if s is None];assert len(standard)==66 and sum(s is not None for s in steps)==429
    tails=[]
    for rec in C.literal['completed_relations']:
        q={}
        for j,shift,c in rec['lower_generator_coefficients']:
            assert j<37;a=pt.fraction(c,'actual_positive_left_coefficient')
            for m,b in G[j].items():at=tuple(x+y for x,y in zip(m,shift));q[at]=(q.get(at,0)+a*b)%p
        values=[q.get(m,0)for m in mons]
        for i,step in enumerate(steps):
            a=values[i]
            if not a or step is None:continue
            values[i]=0
            for at,b in step[2]:values[at]=(values[at]-a*b)%p
        tails.append([values[where[m]]for m in standard])
    M=nmod_mat([[row[j]for row in tails]for j in range(66)],p);four=minor_record(M,p);assert four['rank']==4,'actual positive433 frame must have a nonzero minor'
    variables=tuple('w'+str(i)for i in range(9));ctx=nmod_mpoly_ctx.get(variables,p);w=ctx.gens();Q=[pt.poly(s,variables)for s in C.model['quadrics']];minors=[]
    for d,columns in [(2,Q),(3,[q*v for q in Q for v in w])]:
        m=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),d)];mat=nmod_mat([[int(q.to_dict().get(mon,0))for q in columns]for mon in m],p);minors.append(minor_record(mat,p))
    assert [r['rank']for r in minors]==[15,117]
    D=pt.nonzero(C.a0w['common_denominator'],'actual_original_Pf_D')
    # The candidate monic quartics may have actual poles here; record them
    # without dividing by any of those zero scalars.
    bad=[]
    for i,q in enumerate(E.G[37:]):
        if any(not pt.scalar(str(c.den))for c in q.values()):bad.append(37+i)
    return {'status':'REGULAR_POSITIVE_LEFT433_SPECIFIC_RESIDUAL_FRAME','triangular_columns':429,'positive_left_columns':4,'positive_four_tail_minor':four,'actual_Q2_Q3_minors':minors,'actual_original_Pf_D':D,'monic_quartic_poles_not_inverted':bad}
