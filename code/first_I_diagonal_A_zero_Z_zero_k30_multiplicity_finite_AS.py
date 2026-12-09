"""Scalar k30 unit-end frame and intersection-multiplicity weighted AS bound."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

def scalar_k30_frame(previous,source205):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('ell','p','k'));ell,p,k=a.C.gens()
    data=previous['fresh_positive_ell2_resultant_bidegree_coprime_pairs_and_actual_phase_fiber_count']
    F=a.bound(fmpq_mpoly(data['actual_new_parameter_necessity_F_text'],a.C));assert F.degrees()==(0,15,30)
    a.units=[p,p+1,2*p-1];lc=coefficient(a,F,2,30);bar=coefficient(a,F,2,0)
    assert lc==16*(2*p-1)**6*(p+1)**9 and bar==4*p**8*(p+1)**3;a.unit(lc);a.unit(bar)
    H=a.norm(F,lc);coeffs=[a.norm(coefficient(a,F,2,j),lc)for j in range(31)];assert coeffs[-1]==a.O
    invk=a.Z
    for j in range(1,31):invk=a.sub(invk,a.mul(a.mul(coeffs[j],a.inv(coeffs[0])),a.poly(k**(j-1))))
    assert a.sub(a.mul(a.poly(k),invk),a.O)==a.neg(a.mul(a.inv(coeffs[0]),H))
    # Regenerate every selected 2x2 minor from actual original ell-linear rows.
    oldunits=[fmpq_mpoly(t,a.C)for t in source205['working_unit_texts']]
    rows={r['source_index']:a.decode(r['actual_ell_linear_fraction'])for r in source205['records']}
    records=[]
    for pair in [(1,11),(1,2),(11,2),(1,7),(11,7)]:
        P,Q=[rows[j][0]for j in pair]
        for j in pair:
            saved=a.units;a.units=oldunits;a.unit(rows[j][1]);a.units=saved
        pw=coefficient(a,Q,0,1);qw=-coefficient(a,P,0,1)
        raw=a.bound(a.pmul(pw,P)+a.pmul(qw,Q));assert not raw.degrees()[0];N=raw;U=a.o
        for u in oldunits:
            while N and not N.is_constant()and not N%u:N=N//u;U=a.pmul(U,u)
        assert a.pmul(N,U)==raw;saved=a.units;a.units=oldunits;a.unit(U);a.units=saved;N=primitive(a,N)
        original=N;v=a.poly(N);steps=[]
        while v[0]and v[0].degrees()[2]>=30:
            d=int(v[0].degrees()[2]);w=a.mul(a.norm(coefficient(a,v[0],2,d),v[1]),a.poly(k**(d-30)));before=v
            v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==before;a.unit(v[1]);removed=a.o;pre=v
            for u in a.units:
                while v[0]and not v[0].is_constant()and not v[0]%u:v=a.norm(v[0]//u,v[1]);removed=a.pmul(removed,u)
            assert a.mul(v,a.poly(removed))==pre;a.unit(removed)
            steps.append({'actual_positive_H_weight':a.encode(w),'actual_p_AS_unit_removed_text':str(removed),'actual_new_fraction':a.encode(v)})
        assert v[0].degrees()[2]<30
        records.append({'actual_original_source_pair':list(pair),'actual_original_ell_source_weights':list(map(str,[pw,qw])),'actual_known_AS_unit_content_text':str(U),
            'actual_original_parameter_minor_text':str(original),'positive_k30_reductions':steps,'actual_k_degree_at_most_29_fraction':a.encode(v)})
    return finish(a,st,{'actual_scalar_parameter_necessity_F_text':str(F),'actual_k30_leading_AS_unit_text':str(lc),'actual_k_zero_AS_unit_text':str(bar),
        'actual_monic_k30_necessity':a.encode(H),'actual_all_31_monic_coefficients':list(map(a.encode,coeffs)),
        'actual_inverse_k_action_polynomial_fraction':a.encode(invk),'actual_five_parameter_minor_sources_and_k29_frames':records,
        'logical_bridge':'Fcomesfromactualell2/linearpositiveidentity213. OverR0=QQ[p,(p*(p+1)*(2p-1))^-1],LC16(2p-1)^6(p+1)^9andbar4p8(p+1)^3areunits;F/LCmonic30,constantunit=>R0[k]/Hfreebasis1..k29withdisplayedk-inverse. ThisisnecessarySCALARcurveoveronephysicalparameterp,notASsufficiency;additionalk-dependentworkingunitlocalizationsnotclaimedfreeoverR0. Allfiveactualell-rowminorsfullnativepositive,onlyknownASunitcontentremoved,thenallk<=29usingonlyprovedp-unitdenominators. NoHermitecompletion/unitidealclaim.'})

def intersection_multiplicity_weight(previous,source205):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('ell','p','k'));a.units=[fmpq_mpoly(t,a.C)for t in source205['working_unit_texts']]
    x=previous['fresh_positive_ell2_resultant_bidegree_coprime_pairs_and_actual_phase_fiber_count']
    F,G=[a.bound(fmpq_mpoly(x[t],a.C))for t in ['actual_new_parameter_necessity_F_text','actual_old_parameter_necessity_G_text']]
    R=a.bound(fmpq_mpoly(x['actual_linear_source_text'],a.C));Q=a.bound(fmpq_mpoly(x['actual_reference_Q0_text'],a.C));r0,r1=[coefficient(a,R,0,j)for j in range(2)];q0,q1,q2=[coefficient(a,Q,0,j)for j in range(3)]
    raw=a.bound(a.pmul(q2,a.pmul(r0,r0))-a.pmul(q1,a.pmul(r0,r1))+a.pmul(q0,a.pmul(r1,r1)))
    U=a.bound(fmpq_mpoly(x['actual_AS_unit_removed_text'],a.C));a.unit(U);product=a.pmul(U,F);scale,rem=divmod(raw,product)
    assert not rem and scale.is_constant()and scale;assert a.bound(product*scale.leading_coefficient())==raw
    assert F.degrees()==(0,15,30)and G.degrees()==(0,17,32)and F.gcd(G)==a.o
    intersection=15*32+30*17;bound=2*intersection;envelope=15480+16830+bound;assert intersection==990 and bound==1980 and envelope==34290
    return finish(a,st,{'actual_F_text':str(F),'actual_G_text':str(G),'actual_bad_phase_r0_text':str(r0),'actual_bad_phase_r1_text':str(r1),
        'actual_quadratic_in_r0_r1_expression_text':str(raw),'actual_AS_unit_factor_U_text':str(U),'actual_nonzero_rational_scale_text':str(scale),
        'all_closed_P1_times_P1_total_intersection_multiplicity':intersection,
        'minimum_local_intersection_length_at_any_AS_bad_phase_pair':2,
        'all_closed_Z_zero_and_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':bound,
        'entire_A_zero_finite_exception_envelope_bound_both_u_per_Nak_sign':envelope,
        'logical_bridge':'Fullraw=scale*U*FwithUASunitandraw=q2r0²-q1r0r1+q0r1². AtANYASbadpairr0=r1=0,rawinm²andUinvertible=>F_localinm². G_localinm,finiteintersectionfromgcd1. Inregular2Dlocalringm/m²dimension2,theimagesofF,Gspan<=1=>quotientlocalintersectionArtinlength>=2. Thusatbadpairatmost2ellbyglobalVunitmonicQ0<=localintersectionlength;atgoodASpairr1!=0uniqueell<=localintersectionlength. SumoverASpairs<=sumALLP1xP1intersectionlength990;NOextra254badpairadd. Physicalparams/phaseuniqueand2uroots=>1980/sign. CuZ0empty202/C0empty179/V0empty212glueallC/VZ. Cu15480+badleading16830+1980=34290finiteEXCEPTIONenvelope;outsidecurve/globalAS4OPEN.',
        'proof_scope':'IntersectionlengthcomparisonisananalyticlocalalgebraproofusingfullnativequadraticidentityandASunitfactor,gcd/bidegrees. Notaranktestormodularpointsampling;990isintersectiondegreebound,notexpandedparameterdegree990.'})
