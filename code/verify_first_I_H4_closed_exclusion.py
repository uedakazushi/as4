#!/usr/bin/env python3
"""Original A0/ratio/G6 bridge for both H4 fields after two-step marker proof."""
import argparse,hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,prepare,Point,a0_gates,pencil_gates,coordinate_identities
from first_I_pencil_boundary_field import fresh_quotients,SOURCE
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay
from verify_first_I_H4_two_step_marker import CERT as MARKER_CERT,compute as verify_marker

CERT='certificates/first_I_H4_closed_exclusion.json'

def compute(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);marker=archive(MARKER_CERT);assert verify_marker(marker['certificate'])==marker
    geom,tab,source_checks=fresh_quotients();profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));k,t=pc.gens();H=fmpq_mpoly(profile['H4'],pc);N=2-8*k;D=k*((k+1)*t-8*k-4);qs=[]
    for r in tab['records']:
        q=fmpq_mpoly(r['primitive_quotient'],uc);cs=[pc.from_dict({(a,b):c for(a,b,h),c in q.to_dict().items()if h==i})for i in range(3)];value=cs[2]*N*N+cs[1]*N*D+cs[0]*D*D;quot,rem=divmod(value,H);assert not rem and quot*H==value;qs.append(cs)
    spec=prepare(scratch/'raw');base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());source=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text());candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive']);old=replay(scratch/'old_char0');old.pop('seconds');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');units=generate(scratch/'units')['S21_factors'];cases=[r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4'];points=[];records=[]
    for rec in cases:
        p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);op=Point(pow(p.k,-1,p.p),p.tau,p.p);points.append(p)
        for u in units:p.nonzero(u,'H4_reflected_S21');op.nonzero(u,'H4_original_S21')
        for r in tab['records']:p.nonzero(r['parameter_content'],'H4_quotient_content')
        p.nonzero(str(D),'third_ratio_denominator');root=p.scalar(str(N))*pow(p.scalar(str(D)),-1,p.p)%p.p;p.nonzero(str(qs[0][2]),'H4_quotient_leading');chosen=None
        for j in range(1,15):
            linear=qs[0][2]*qs[j][1]-qs[j][2]*qs[0][1]
            if p.scalar(str(linear)):constant=qs[0][2]*qs[j][0]-qs[j][2]*qs[0][0];assert not((linear*N+constant*D)%H);chosen=j;break
        assert chosen is not None
        if rec['curve']==15:
            nn=next(r for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if r['pole']=='C1'and r['original_curve']==38);previous=next(r['polynomial']for r in nn['factors']if r['degree']==59)
        else:
            nn=next(r for r in archive('research_inputs/first_I_G7_scalar_pole_intersections.json')['records']if r['original_curve']==38);previous=next(f['polynomial']for f in nn['factors']if f['degree']==154)
        assert fmpz_poly(rec['field_polynomial']).gcd(fmpz_poly(previous)).degree()==0
        a0=a0_gates(p,model,candidate,literal,witness)
        for u in model['parameter_contents']+source['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'H4_original_normalization')
        for r in old['records'][:2]:
            for u in r['used_quadric_contents']:p.nonzero(u['parameter_content'],'H4_old_two_quadric_contents')
        override={2:{'kernel_coefficients':profile['kernel_coefficients'],'primitive_contents':[r['parameter_content']for r in profile['quadrics']],'positive_membership_certificate':MARKER_CERT,'exclusion_kind':'two_step_quadric_marker'}}
        gate=pencil_gates(p,eight,geom,exceptions,projective=True,excluded_root=root,kernel_overrides=override);assert gate['exception_records'][2]['kernel_rank']==5 and gate['infinity_rank']==6
        rejected=False
        try:pencil_gates(p,eight,geom,exceptions,projective=True,excluded_root=(root+1)%p.p,kernel_overrides=override)
        except AssertionError:rejected=True
        assert rejected
        records.append({'curve':rec['curve'],'field_degree':rec['field_degree'],'witness':rec['witness'],'original_A0_regularity':a0,'unique_common_root_linear_eliminant_index':chosen,'old_two_and_new_five_kernel_gates':gate,'coprime_with_previous_same_degree_field':True,'actual_changed_ratio_root_rejected':True});print('PASS_H4_CLOSED_NON_AS',rec['field_degree'],'seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in records)==213;coord=coordinate_identities(model,json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'],eight,geom,points);assert time.monotonic()-start<600;pins=[MARKER_CERT,'research_inputs/first_I_pencil_gate_intersections.json','research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz',SOURCE]
    report={'status':'ALL213_H4_PENCIL_GATE_CLOSED_COEFFICIENT_PAIRS_NON_AS','records':records,'fresh_two_step_marker_proof':True,'fresh_all15_quotient_and_missing_marker_source_checks':source_checks,'all15_quotients_vanish_at_third_root_mod_H4':True,'fresh_old_all65_char0':old,'fresh_original_coordinates_and_G6':coord,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['Original A0 regularity holds at both irreducible fields. All15 quotient source identities and the nonzero linear eliminant show the only remaining common root is the third old ratio.','The fresh two-step original quadric marker proof excludes every vector of its five-dimensional kernel with m1 nonzero.','The first two old kernels retain their positive P*m1 identities and all used units. Deflating the separately proved third-root factor leaves coprime linear quotients;infinity has rank6.','Every other rank6 kernel has both markers zero by inherited characteristic-zero augmented-minor identities. Original coordinate identities and fixedG6 exclude the remaining chart.','Both new field polynomials are coprime with the previous fields of equal degree,so the union with nineteen fields4415 has twenty-one fields4628 pairs.'],'limits':['D4 rank2-pencil degeneration and other boundary/coverage obligations remain open.','Full AS4 is incomplete;inherited independent audit statuses are retained.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute(ROOT/'work/first_I_H4_closed_exclusion')
    if args.generate:assert not(ROOT/CERT).exists(),'do not overwrite fixed evidence';(ROOT/CERT).write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(CERT),'H4 all213 bridge replay mismatch'
