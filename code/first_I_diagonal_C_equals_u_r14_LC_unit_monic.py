"""Cu: exclude both pure-k LC factors by positive identities and build the global monic r14 frame."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish

INPUT='research_inputs/first_I_diagonal_C_equals_u_r14_LC_cubic_quintic_two_scalar_positive_unit_weights.json.gz'

def two_closed_LC_units(previous,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('r','k'));old=arithmetic(('m','r','k'));sources=[]
    for rec in previous['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3']['records']:
        P=fmpq_mpoly(rec['actual_primitive_necessary_parameter_polynomial_text'],old.C);assert not P.degrees()[0];sources.append(a.bound(a.C.from_dict({(int(mo[1]),int(mo[2])):q for mo,q in P.to_dict().items()})))
    assert [P.degrees()for P in sources]==[(14,36),(22,48)];r,k=a.C.gens();expected=[k**3+2*k*k+k+6,2*k**5+k**4-2*k**3-4*k*k-4*k+3];records=[]
    for i,rec in enumerate(fixed['records']):
        f=a.bound(fmpq_mpoly(rec['actual_k_polynomial_text'],a.C));assert f==expected[i];assert rec['actual_two_original_scalar_texts']==list(map(str,sources));W=[a.bound(fmpq_mpoly(t,a.C))for t in rec['actual_positive_QQ_r_k_weights']];assert len(W)==2 and all(not P or P.degrees()[1]<f.degrees()[1]for P in W);total=a.z
        for P,w in zip(sources,W):total=a.bound(total+a.pmul(P,w))
        q=a.bound(fmpq_mpoly(rec['actual_k_polynomial_correction_weight_text'],a.C));assert a.bound(total-a.pmul(q,f))==a.o
        quotient,remainder=divmod(total-a.o,f);assert not remainder and quotient==q;assert a.pmul(q,f)==total-a.o
        records.append({'case':rec['case'],'actual_k_polynomial_text':str(f),'actual_positive_two_scalar_weights':list(map(str,W)),'actual_k_polynomial_correction_weight_text':str(q),'full_native_QQ_r_k_identity_is_one':True})
    assert len(records)==2
    return finish(a,st,{'all_closed_Cu_both_LC_k_factors_original_AS_empty':True,'actual_two_original_scalar_necessity_texts':list(map(str,sources)),'actual_positive_closed_LC_unit_records':records,'all_k_embeddings_retained_by_full_QQ_polynomial_identity':True})

def monic_r14_and_true_r(previous,closed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('r','k'));r,k=a.C.gens();old=arithmetic(('m','r','k'));source=previous['fresh_global_M_adic_actual_14_nonzero_necessities_and_P_unit'];a.units=[]
    for text in source['working_unit_texts']:
        P=fmpq_mpoly(text,old.C)
        if P.degrees()[0]or P.degrees()[1]:continue
        U=a.C.from_dict({(0,int(mo[2])):q for mo,q in P.to_dict().items()});assert U;a.units.append(U)
    for rec in closed['actual_positive_closed_LC_unit_records']:a.units.append(fmpq_mpoly(rec['actual_k_polynomial_text'],a.C))
    F=a.bound(fmpq_mpoly(closed['actual_two_original_scalar_necessity_texts'][0],a.C));assert F.degrees()[0]==14;LC=coefficient(a,F,0,14);assert not LC.degrees()[0];audit=a.unit(LC);scalar,ff=LC.factor();back=a.C.constant(scalar)
    for f,e in ff:
        a.unit(f)
        for j in range(int(e)):back=a.pmul(back,f)
    assert back==LC;H=a.norm(F,LC);coefficients=[a.norm(coefficient(a,F,0,j),LC)for j in range(15)];assert coefficients[-1]==a.O
    for v in coefficients:a.unit(v[1]);assert not v[0].degrees()[0]and not v[1].degrees()[0]
    assert a.total(a.mul(v,a.poly(r**j))for j,v in enumerate(coefficients))==H
    actions=[]
    for j in range(14):
        col=[a.Z for i in range(14)]
        if j<13:col[j+1]=a.O
        else:col=[a.neg(v)for v in coefficients[:-1]]
        lhs=a.sub(a.poly(a.pmul(r,r**j)),a.total(a.mul(v,a.poly(r**i))for i,v in enumerate(col)));weight=a.Z if j<13 else a.O;assert lhs==a.mul(weight,H)
        actions.append({'basis_r_power':j,'actual_true_r_column':list(map(a.encode,col)),'actual_monic_r14_reconstruction_weight':a.encode(weight)})
    return finish(a,st,{'actual_original_r14_scalar_necessity_text':str(F),'actual_LC_text':str(LC),'actual_LC_AS_unit_audit':audit,'actual_LC_factorization':{'numeric':str(scalar),'factors':[[str(f),int(e)]for f,e in ff]},'actual_pure_k_base_AS_unit_texts':list(map(str,a.units)),'actual_monic_r14_fraction':a.encode(H),'actual_all15_pure_k_monic_coefficients':list(map(a.encode,coefficients)),'actual_true_r_all14_columns':actions,'global_monic_r14_free_rank_over_pure_k_base':14,'all_full_monic_reconstruction_and_true_r_columns_exact':True,'global_fixed_kappa_normalized_AS_fiber_bound_both_u_per_sign':84,'no_r_inverse_or_other_unknown_parameter_norm_assumed':True})
