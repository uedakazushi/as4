#!/usr/bin/env python3
"""Fresh exact selected S(17,5) identity, sufficient for a regular specific frame.
No full-plane Q4 upper bound or AS conclusion is certified here.
"""
import argparse,hashlib,json,signal,time
from flint import nmod_mat
from exact_parameter_fraction import RF
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_double_cubic_generic_exclusion import Division
from first_I_graph_positive_quartic_basis import table
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF
from fixed_certificate_archive import write_new_archive
BASIS='research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
LITERAL='research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz'
CERT='certificates/first_I_C4_selected_positive_quartic_pair.json.gz'


def compute():
    start=time.monotonic();work=ROOT/'work/first_I_C4_selected_positive_quartic_pair';work.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second selected-pair protocol')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    inventory=archive('research_inputs/first_I_A0_scalar_factors.json');base.initialize(inventory['factors'],screen=True)
    E=Division(archive(BASIS));G=[{m:VF.from_old(c)for m,c in q.items()}for q in E.G];zero=VF();T=table(G[:37],4,E.key);mons,where,steps=T
    standard=[m for m,s in zip(mons,steps)if s is None];assert len(standard)==66;piv=[standard.index(m)for m in E.LM[37:]]
    for a,q in enumerate(G[37:]):
        assert all(m in standard for m in q)
        for b,h in enumerate(E.LM[37:]):assert not(q.get(h,zero)-(VF(1)if a==b else zero))
    i,j=17,5;lcm=tuple(max(a,b)for a,b in zip(E.LM[i],E.LM[j]));assert sum(lcm)==4
    poly={};maxcore=0
    def checked(c):
        nonlocal maxcore
        maxcore=max(maxcore,len(c.num));assert len(c.num)<=16384,'selected signed core16384';assert all(abs(v)<=128 for v in c.valuations)
        return c
    for h,sign in [(i,1),(j,-1)]:
        shift=tuple(a-b for a,b in zip(lcm,E.LM[h]))
        for m,c in G[h].items():
            at=tuple(a+b for a,b in zip(m,shift));poly[at]=checked(poly.get(at,zero)+c if sign==1 else poly.get(at,zero)-c)
    values=[poly.get(m,zero)for m in mons];trace=[]
    for row,step in enumerate(steps):
        c=values[row]
        if not c or step is None:continue
        h,shift,tail=step;values[row]=zero
        trace.append([h,list(shift),str(c.num),list(c.valuations)])
        for at,b in tail:values[at]=checked(values[at]-c*b)
    normal=[values[where[m]]for m in standard];coeff=[normal[z]for z in piv]
    for col,m in enumerate(standard):
        v=normal[col]
        for h,q in enumerate(G[37:]):
            if m in q:v=checked(v-coeff[h]*q[m])
        assert not v,('actual generic selected-pair remainder',col)
    # Every coefficient uses only the original19 factors; verify their units
    # at a reduction of the irreducible618 field. This proves field-wide units.
    p,k,tau=1013,789,637;pt=Point(k,tau,p)
    factor_values=[pt.nonzero(str(s),'all19_actual_factors')for s in base.FACTORS]
    def pointvf(c):
        v=pt.scalar(str(c.num))
        for e,a in zip(c.valuations,factor_values):v=v*pow(a,e,p)%p
        return v
    cpoint=[pointvf(c)for c in coeff];literal=archive(LITERAL);C=[[pt.fraction(c,'old_C_regular')for c in rec['quartic_coefficients']]for rec in literal['completed_relations']]
    assert int(nmod_mat(C,p).rank())==3 and int(nmod_mat(C+[cpoint],p).rank())==4
    # Actual change of the selected remainder must fail the four-row identity.
    bad=next(n for n in range(66)if n not in piv)
    damaged=normal[bad]+VF.from_old(RF(1))
    for h,q in enumerate(G[37:]):
        if standard[bad]in q:damaged=damaged-coeff[h]*q[standard[bad]]
    assert damaged
    # Units are justified only on this fixed irreducible coefficient factor.
    elim=json.loads((ROOT/'work/first_I_E_pair_27_27/resultant.json').read_text());g=next(r['field_polynomial']for r in elim['factors']if r['degree']==618)
    from flint import fmpz_poly
    assert int(fmpz_poly(g)(k))%p==0
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');H=atlas['finite_residual_factored_polynomial'][27];R=next(r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']if r['polynomial']==H)
    assert not pt.scalar(H)and not pt.scalar(R)
    result={'status':'EXACT_SELECTED_POSITIVE_QUARTIC_IDENTITY_AND_C4_REGULAR_SPECIFIC_FRAME',
        'pair':[i,j],'lcm':list(lcm),'first37_positive_division_steps':len(trace),'first37_trace_sha256':hashlib.sha256(json.dumps(trace).encode()).hexdigest(),
        'four_RREF_coefficients':[{'core':str(c.num),'valuations':list(c.valuations)}for c in coeff],
        'all66_standard_coefficients_exact':True,'original495_coordinate_identity_exact_via_triangular_division':True,'maximum_signed_core_terms':maxcore,
        'irreducible_field_polynomial':g,'field_degree':618,'unit_witness':[p,k,tau],'all19_factors_nonzero':factor_values,
        'old_C_rank':3,'selected_four_RREF_coefficients_modp':cpoint,'new_frame_rank':4,'actual_remainder_plus_one_rejected':{'standard_index':bad},
        'pinned_inputs':{f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest()for f in [BASIS,LITERAL,'research_inputs/first_I_A0_scalar_factors.json','code/first_I_valuation_parameter_fraction.py','code/first_I_factored_parameter_fraction.py']},
        'limits':['This proves one positive quartic identity and a specific regular frame, not all172 S pairs or a full-plane Q4 upper bound.','Full618-field tau reconstruction, original Pf witness unit, AS gates and all-closed exclusion are separate obligations.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'selected positive quartic identity replay mismatch'
