#!/usr/bin/env python3
"""Bridge the exact H4/F15 five-kernel identity to the original AS exclusion."""
import argparse,hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,prepare,Point,a0_gates,pencil_gates,coordinate_identities
from first_I_pencil_boundary_field import fresh_quotients,SOURCE
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay
from verify_first_I_H4_F15_kernel_membership import CERT as KERNEL_CERT,compute as verify_membership

CERT='certificates/first_I_H4_F15_closed_exclusion.json'

def compute(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    member=archive(KERNEL_CERT);fresh_member=verify_membership(member['certificate']);assert fresh_member==member
    assert member['status']=='H4_F15_FIVE_KERNEL_P_TIMES_M1_POSITIVE_MEMBERSHIP_ALL70_ROWS'
    geom,tab,source_checks=fresh_quotients();profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile']
    rec=next(r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4'and r['curve']==15)
    p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);op=Point(pow(p.k,-1,p.p),p.tau,p.p)
    pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));k,t=pc.gens();H=fmpq_mpoly(profile['H4'],pc);N=2-8*k;D=k*((k+1)*t-8*k-4)
    p.nonzero(str(D),'third_ratio_denominator');root=p.scalar(str(N))*pow(p.scalar(str(D)),-1,p.p)%p.p;qs=[]
    for r in tab['records']:
        p.nonzero(r['parameter_content'],'H4_quotient_content');q=fmpq_mpoly(r['primitive_quotient'],uc);cs=[pc.from_dict({(a,b):c for(a,b,j),c in q.to_dict().items()if j==i})for i in range(3)];qs.append(cs)
        value=cs[2]*N*N+cs[1]*N*D+cs[0]*D*D;quot,rem=divmod(value,H);assert not rem and quot*H==value
    a=qs[0][2];p.nonzero(str(a),'H4_quotient_leading_coefficient');selected=None
    for j in range(1,15):
        linear=a*qs[j][1]-qs[j][2]*qs[0][1]
        if p.scalar(str(linear)):
            constant=a*qs[j][0]-qs[j][2]*qs[0][0];assert not((linear*N+constant*D)%H);selected=j;break
    assert selected is not None
    # A same-degree field in the previous union must be compared by its
    # polynomial,not identified by its degree.
    oldnorm=next(r for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if r['pole']=='C1'and r['original_curve']==38)
    previous=next(r['polynomial']for r in oldnorm['factors']if r['degree']==59)
    assert fmpz_poly(rec['field_polynomial']).gcd(fmpz_poly(previous)).degree()==0
    spec=prepare(scratch/'raw');base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());source=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
    candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive'])
    old=replay(scratch/'old_char0');old.pop('seconds');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    for u in generate(scratch/'units')['S21_factors']:p.nonzero(u,'H4_reflected_S21');op.nonzero(u,'H4_original_S21')
    a0=a0_gates(p,model,candidate,literal,witness)
    for u in model['parameter_contents']+source['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'H4_original_normalization')
    for r in old['records'][:2]:
        for u in r['used_quadric_contents']:p.nonzero(u['parameter_content'],'H4_first_two_old_quadric_contents')
    override={2:{'kernel_coefficients':profile['kernel_coefficients'],'primitive_contents':[r['parameter_content']for r in profile['quadrics']]+[profile['target']['parameter_content']],'positive_membership_certificate':KERNEL_CERT}}
    gate=pencil_gates(p,eight,geom,exceptions,projective=True,excluded_root=root,kernel_overrides=override)
    assert gate['exception_records'][2]['kernel_rank']==5 and gate['exception_records'][2]['pencil_rank']==3 and gate['infinity_rank']==6
    bad=False
    try:pencil_gates(p,eight,geom,exceptions,projective=True,excluded_root=(root+1)%p.p,kernel_overrides=override)
    except AssertionError:bad=True
    assert bad,'changed certified ratio root not rejected'
    rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,[p]);assert time.monotonic()-start<600
    pins=[KERNEL_CERT,'research_inputs/first_I_pencil_gate_intersections.json','research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz',SOURCE]
    report={'status':'ALL59_H4_F15_CLOSED_COEFFICIENT_PAIRS_NON_AS','field_degree':59,'curve':15,'witness':rec['witness'],'fresh_all70_kernel_membership':True,'fresh_original_quotient_checks':source_checks,'all15_quotients_vanish_at_third_ratio_mod_H4':True,'unique_common_root_linear_eliminant_index':selected,'third_ratio_mod_prime':root,'coprime_with_previous_C1_F38_degree59_field':True,'original_A0_regularity':a0,'first_two_old_and_new_five_dimensional_kernel_gates':gate,'fresh_old_all65_char0':old,'fresh_original_coordinates_and_G6':coord,'actual_changed_ratio_root_rejected':True,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['All15 original primitive quotient evaluations vanish at the third old ratio modulo H4. A nonzero linear eliminant and quadratic leading coefficient give exactly that common root and no additional infinity root.','All30 exact kernel components and a nonzero five-column minor identify the entire rank3 pencil kernel. The independently replayed all70-row positive identity puts P*m1 in the restricted original Q ideal.','Original A0 regularity and the first two old positive kernel identities hold in the number field. After the separately certified third-root factor is removed,the remaining quotients are coprime.','Rank6 kernels have both markers zero by the inherited characteristic-zero augmented-minor identities. Infinity has rank6. The original coordinate identities and fixed-G6 theorem complete AS exclusion in all embeddings and both signs.'],'limits':['The H4/F38 degree154 field and D4 coordinate degeneration remain open.','The generic-source and fixed-G6 written dependencies retain their previous audit status. Full AS4 classification is incomplete.']}
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();result=compute(ROOT/'work/first_I_H4_F15_closed_exclusion')
    if args.generate:assert not(ROOT/CERT).exists(),'do not overwrite fixed evidence';(ROOT/CERT).write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(CERT),'H4/F15 closed exclusion replay mismatch'
