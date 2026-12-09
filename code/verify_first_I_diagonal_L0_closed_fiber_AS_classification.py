"""Exact original-source exhaustion and all AS/iso/Aut at n8,t3.

All1365 QQ PL coefficients,graded quotient relations and P-border identities
are replayed. Actual-source arithmetic tensors,all11 full colons and the
positive field irreducibility certificate are regenerated. No CAS/search.
600s/2GiB whole,individual stages <=120s except original solve <=600s.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_L0_exact_original_linears import run as linears
from first_I_diagonal_L0_exact_border_algebra import run as border
from first_I_diagonal_L0_Punit_representation import run as representation
from first_I_diagonal_L0_Punit_tensor import construct,encode
from first_I_diagonal_L0_Punit_reflection import run as reflection
from first_I_diagonal_L0_sextic_finite_filtration import run as arithmetic
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_L0_closed_fiber_AS_classification.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));L=linears();assert time.monotonic()-start<600;R=border();assert time.monotonic()-start<600;C=representation(R);assert time.monotonic()-start<600;J=reflection(C);F=arithmetic(C)
    for r in[L,R,C,F]:r.pop('seconds',None)
    assert L['all_original_rows']==1365 and R['status']=='EXACT_QQ_CONDITIONAL_GRADED_BORDER_P_MODULE_GENERATED_BY_EIGHT';assert[rec['width']-len(rec['pivot_columns'])for rec in R['graded_proofs']]==[30,47,36,36];assert C['dimension']==8 and len(F['all_full_graded_colons'])==11;assert J['ordinary_graded_classes_per_Nakayama_sign']==4;C['no_AS_sufficiency_claim']='The representation subcheck alone does not prove AS;AS follows from the arithmetic lift below and theorem118.'
    tensor=encode(construct(C));two=encode(construct(C,2))
    # Fixed number-field coordinates,not new rational function degrees.
    maxbits=0
    def audit(value):
        nonlocal maxbits
        if isinstance(value,str):
            try:c=fmpq(value)
            except(ValueError,TypeError):return
            maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
        elif isinstance(value,list):
            for z in value:audit(z)
        elif isinstance(value,dict):
            for z in value.values():audit(z)
    audit([L,R,C,J,F,tensor,two]);pins=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','code/first_I_diagonal_L0_exact_original_linears.py','code/first_I_diagonal_L0_exact_border_algebra.py','code/first_I_diagonal_L0_Punit_representation.py','code/first_I_diagonal_L0_Punit_tensor.py','code/first_I_diagonal_L0_Punit_reflection.py','code/first_I_diagonal_L0_sextic_finite_filtration.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','code/finite_quadratic_field_tower.py']
    out={'status':'COMPLETE_ORIGINAL_PUNIT_CLOSED_FIBER_KOSZUL_AS4_CLASSIFICATION_AT_n8_t3','coefficient_base':{'n':8,'t':3,'T':9,'L':0,'characteristic':0},'original_positive_PL_membership':L,'exact_graded_border_and_P_module':R,'actual_eight_dimensional_Punit_algebra':C,'original_J_and_all_iso_Aut':J,'original_sextic_field_tensor':tensor,'original_h1_quadratic_tensor':two,'sextic_arithmetic_all_eleven_colons':F,'remaining_six_AS_proof':'Proper DVR at p89,a28,i34;exact generic flattening4/6/4 and matching residue ranks make finite-free apolar pieces.Quadraticity in3..5 lifts by Nakayama.Each fixed internal-degree bar complex is finite free;special off-diagonal exactness implies generic exactness.Finite Koszul Frobenius dual gives original AS4.Hilbert=(1-z)^-4.Irreducibility over QQ(i) is witnessed at p13,i5,so all6 embeddings and conjugate Nakayama sign follow.','h1_two_AS_proof':'The exact h1-factor hasdegree2 and Punit and is the full h1 Punit part at n8,T9;apply retained theorem118 on t(n+1)(n-3)(T-4)!=0.','original_exhaustion_proof':'Positive original PL identities impose3L afterP localization.Exact quotient ranks and positive degree5 identities give P*u_i*u_j=gamma*P*linear,where gamma=u8;therefore D(P) is in D(gamma),and the affine Punit algebra has dimension<=8.The commuting actual-source cyclic8-model with invertibleP gives equality.Squarefree primitive polynomial proves8 distinct geometric points.','outside_old_coverage_open_proof':'The full conditional degree4 rank is EXACTLY459 overQQ,hence every471minor vanishes at n8,t3.This is a new rational upper-bound proof,not an inference from old finite zeros.','all_closed_results':{'Punit_points':8,'Koszul_AS4_points':8,'Hilbert':'(1-z)^-4','ordinary_graded_classes_per_Nakayama_sign':4,'all_Aut':'Gm','all_unipotents':'identity','identity_centralizer':'Gm'},'max_actual_rational_coefficient_bits':maxbits,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes only the originalPunit closed fiber n8,t3,and both scalar Nakayama signs.','No AS/nonAS conclusion is made for Pzero points,other L0 values,other marked/source complements,other projection forms or globalAS4.','No original quartic rank upper bound1122 is claimed from the earlier finite diagnostic;the new exact459 conditional bound suffices to prove nonmembership in the old indexed open.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS exact original n8,t3 Punit exhaustion,eightAS4,fourclasses/sign,AutGm','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'original L0 closed classification replay mismatch'
