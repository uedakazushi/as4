#!/usr/bin/env python3
"""Original threeL-conditional L/M normal-nil exclusion on an explicit open.

Fresh original6variable systems and all positive identities are regenerated.
ThreeL remains a hypothesis; no unconditional L/M source exhaustion claim.
120s stages/600s whole/2GiB;all original bounds retained.
"""
import argparse,hashlib,json,signal,time,resource
from flint import fmpq_poly,fmpq
from first_I_diagonal_LM_normal_nil_exact_system import construct
from first_I_diagonal_LM_normal_nil_positive_exclusion import run as positive
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_LM_conditional_normal_nil_exclusion.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));records=[]
    for component in['L','M']:
        *unused,native=construct(component);w=positive(component);assert w['all90_final_coefficient_checks_zero']and w['conditional_threeL_required'];assert w['small_source_rank']==(13 if component=='L'else 14);signal.alarm(120);D=fmpq_poly([0,1])*fmpq_poly([-1,0,0,0,1])
        def add(q):
            nonlocal D
            assert q;q=q//q.gcd(q.derivative());q=q/q.leading_coefficient();D=D*(q//D.gcd(q));D=D/D.leading_coefficient();assert D.degree()<=24000
            assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in D.coeffs())
        def poly(data):
            dd={m[0]:fmpq(c)for m,c in data};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
        add(fmpq_poly([fmpq(x)for x in w['scalar_denominator_support']]))
        def walk(value):
            if isinstance(value,dict):
                if set(value)=={'real','imag','den'}:add(poly(value['den']))
                else:
                    for v in value.values():walk(v)
            elif isinstance(value,list):
                for v in value:walk(v)
        walk(native)
        for c in native['actual_pivot_scalars']:
            a,b=poly(c['real']),poly(c['imag']);add(a*a+b*b)
        assert D(2)and D(fmpq(1,2));degree=D.degree();reciprocal=fmpq_poly(list(reversed(D.coeffs())));joint=D*(reciprocal//D.gcd(reciprocal));joint=joint/joint.leading_coefficient();assert joint.degree()<=2*degree and joint(2);assert time.monotonic()-start<600
        record={'component':component,'fresh_original_threeL_and_normal_nil_system':native,'fresh_all6_positive_P_times_coordinate_identities':w,'full_closed_open_Delta':list(map(str,D.coeffs())),'Delta_degree':degree,'joint_both_nil_open_Delta_times_reciprocal':list(map(str,joint.coeffs())),'joint_degree':joint.degree(),'u2_and_half_exact_nonzero_seeds':True,'both_nil_logic':'u->1/u fixes the source n,t and exchanges vplus,vminus;the joint reciprocal open checks both.','open_logic':'All actual original kernel denominators and Gaussian norms of its six nonzero pivots,plus every scalar denominator in the positive derivation,are included.No arbitrary special-fiber rank inference.'};records.append(record);print('PASS conditional original normalnil open',component,'Delta_degree',degree,'joint_degree',joint.degree(),'seconds',time.monotonic()-start,flush=True);signal.alarm(0)
    pins=['code/first_I_diagonal_LM_normal_nil_exact_system.py','code/first_I_diagonal_LM_normal_nil_positive_exclusion.py','code/first_I_bounded_univariate_rref.cpp','code/first_I_univariate_fraction.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_FIFTEEN_NECESSARY_QUADRICS.tex','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz']
    out={'status':'ORIGINAL_THREEL_CONDITIONAL_LM_PUNIT_CANDIDATES_HAVE_NO_NORMAL_NIL_ON_EXPLICIT_NONEMPTY_CLOSED_OPEN','source_domain':'L:n=(u+1/u)^2-1;Mplus:n=u+1/u+1;t=u+1/u;u*(u4-1)!=0;all original threeL are explicit additional hypotheses.','two_exact_original_positive_exclusions':records,'projective_exclusion_proof':'The source6 coordinates are exactly the kernel of threeL+three Bv equations on Deltaunit.Each originalQ/Pf15 vanishes,while each P*zj is a positive combination of them.Thus Punit forces all6 zj0,hence the original projective top tensor is zero,impossible.','normal_nil_implication':'v2=0 on the original symmetricU. If v is normal in the dual algebra then v*x*v=0 for each x,so w(v,-,v,-)=0. The latter stronger linear branch has been excluded under the stated conditions.','both_signs':'Apply the formal Gaussian coefficient conjugation to the entire verified polynomial identity for the opposite scalarNakayama sign;no realness assumption on closed parameters is imposed.','limits':['ThreeL has NOT been proved necessary on the whole L/M source.','The explicit finite u complement of these opens is not excluded by this certificate.','Full nine-variable normalnil P2 membership was only finite-guided;the QQ(u) std/lift and degree3 fractionfree attempts stopped at120s and are not adopted.','Original L/M candidate exhaustion,other source complements/forms and completeAS4 remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    assert time.monotonic()-start<600;print('PASS exact conditional L/M normalnil exclusion','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'conditional L/M normalnil exclusion certificate mismatch'
