#!/usr/bin/env python3
"""Independent original RAW495-row proof on a critical A0 pole.

Rebuild all710 necessary columns and the target;convert integer-profile
weights back to ORIGINAL columns;then replay every495 original equation.
The post-A0 proof uses actual old positive kernels,not a Q3 gate on Q2.
"""
import argparse,hashlib,json,math,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities
from first_I_degree4_rank_syzygies import sources,MONS,MI
from first_I_pencil_boundary_field import Field
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_other_curves_rank_bound import extra_pfaffians
from first_I_E_pair_intersection import build
from verify_first_I_E_kernel_weight_cross_exclusion import reciprocal
from replay_first_I_single_flag_exceptions import replay
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

INPUT='research_inputs/first_I_critical_Q2_L8_dixon_input_v2.json.gz'
DISCOVERY='research_inputs/first_I_critical_Q2_L8_dixon_discovery_v2.json.gz'
CERT='certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_critical_Q2_reflected_L8_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second original critical PA0 replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=archive(INPUT);proposal=archive(DISCOVERY)
    for p,d in proposal['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    assert proposal['input']==INPUT and proposal['selected_source_indices']==inp['selected_source_indices']
    spec,data=sources(scratch/'raw');assert spec['fresh_source_sha256']==inp['fresh_original_source_sha256'];raw=scratch/'raw/work'
    model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text());extra=json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text());rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets']
    F=Field(inp['field_record']);assert F.record=={'field_polynomial':[-1,4,3],'tau_numerator':[4,12],'tau_denominator':[1]};tau=F.mul(F.A,F.inv(F.B));cache={}
    def coefficient(ts):
        if ts not in cache:
            grouped={}
            for a,b,c in ts:
                dd=grouped.setdefault(int(b),{});dd[int(a)]=dd.get(int(a),fmpq(0))+c
            by_tau={b:fmpq_poly([dd.get(a,0)for a in range(max(dd)+1)])%F.G for b,dd in grouped.items()};v=F.zero
            for b in range(max(by_tau,default=0),-1,-1):v=(F.mul(v,tau)+by_tau.get(b,F.zero))%F.G
            cache[ts]=v
        return cache[ts]
    columns=[{at:coefficient(ts)for at,ts in source.items()if coefficient(ts)}for source in data[:708]]
    ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for text in extra_pfaffians(scratch/'raw'):
        grouped={}
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():grouped.setdefault(MI[4][e[:9]],[]).append((e[9],e[10],c))
        columns.append({at:coefficient(tuple(ts))for at,ts in grouped.items()if coefficient(tuple(ts))})
    assert len(columns)==710
    target={}
    for text,source in zip(spec['A0']['linear_coefficients'],data[708:717]):
        p=fmpq_mpoly(text,F.qc);assert all(not u for i,j,u in p.to_dict());a=coefficient(tuple((i,j,c)for(i,j,u),c in p.to_dict().items()))
        for at,ts in source.items():target[at]=(target.get(at,F.zero)+F.mul(a,coefficient(ts)))%F.G
    target={at:c for at,c in target.items()if c}
    def primitive(source):
        D=math.lcm(*(int(v.denominator)for q in source.values()for v in q.coeffs()))if source else 1
        out={at:[int(q[i]*D)for i in range(2)]for at,q in source.items()};content=math.gcd(*(v for pair in out.values()for v in pair))if out else 1;assert content>0
        return {str(at):[v//content for v in pair]for at,pair in out.items()},[D,content]
    for j,source in enumerate(columns):assert primitive(source)[1]==inp['all_source_integer_unit_scalings'][j]
    normalized_target,target_scale=primitive(target);assert normalized_target==inp['integer_target']and target_scale==inp['target_integer_unit_scaling']
    total=[F.zero for at in range(495)];original_weights={};Dt,Ct=target_scale
    assert len(proposal['integer_basis_weights'])==len(inp['selected_source_indices'])
    for slot,j in enumerate(inp['selected_source_indices']):
        normalized,scale=primitive(columns[j]);assert normalized==inp['selected_integer_sources'][slot]
        D,C=scale;w=fmpq_poly(list(map(fmpq,proposal['integer_basis_weights'][slot])))*fmpq(Ct*D,Dt*C);w%=F.G
        if w:original_weights[str(j)]=F.encode(w)
        for at,a in columns[j].items():total[at]=(total[at]+F.mul(a,w))%F.G
    assert all(total[at]==target.get(at,F.zero)for at in range(495)),'ALL495 ORIGINAL unnormalized source rows'
    # Establish explicitly that the target really is a unit times P*A0.
    names=tuple('w'+str(i)for i in range(9));P=NumberFieldPolys(F,9);images=[{tuple(int(a==j)for a in range(9)):F.one}for j in range(9)];pm=P.text(model['P'],names,images);praw={}
    for at,ts in data[708].items():
        m=list(MONS[4][at]);assert m[0]>0;m[0]-=1;c=coefficient(ts)
        if c:praw[tuple(m)]=c
    assert pm and praw;m=next(iter(pm));unit=F.mul(praw.get(m,F.zero),F.inv(pm[m]));assert unit and praw==P.scale(pm,unit)
    for j,source in enumerate(data[708:717]):
        actual={MONS[4][at]:coefficient(ts)for at,ts in source.items()if coefficient(ts)};assert actual==P.mul(praw,images[j]),('actual P*w target layout',j)
    scalar=lambda text:coefficient(tuple((i,j,c)for(i,j,u),c in fmpq_mpoly(text,F.qc).to_dict().items()if not u))
    assert scalar(spec['A0']['denominator'])
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial'];ref={r['polynomial']:r['reciprocal_primitive_factor']for r in support['primitive_reciprocal_factors']}
    for j in range(14,27):assert scalar(fs[j])and scalar(ref[fs[j]]),'actual W*rhoW is a unit'
    elimination=build(0,2);signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    assert [(a['degree'],a['field_polynomial'])for a in elimination['factors']]==[(1,[-1,1]),(2,[-1,4,3])]
    assert not scalar(fs[0])and not scalar(ref[fs[2]])and scalar('k+1')
    old=replay(scratch/'all65');old.pop('seconds');assert old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    point=None;post=None
    for r in inp['finite_consistency_only']:
        candidate=Point(r['k'],r['tau'],r['prime'])
        try:post=pencil_gates(candidate,eight,geom,literal)
        except AssertionError:continue
        point=candidate;break
    assert point is not None,'actual post-A0 gates on the critical field'
    for text in model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator']]:point.nonzero(text,'actual original source normalizer')
    coord=coordinate_identities(model,rows,eight,geom,[point]);g=fmpz_poly([-1,4,3]);rg=reciprocal(g);assert g.gcd(rg).degree()==0
    pins=[INPUT,DISCOVERY,'code/first_I_critical_Q2_L8_dixon_export.py','code/first_I_critical_Q2_L8_dixon_repair.py','code/first_I_critical_Q2_L8_dixon_run_v2.py',
      'code/first_I_other_curves_rank_bound.py','certificates/first_I_E_all_mixed_support.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz']
    result={'status':'ALL_FOUR_Q2_RECIPROCAL_L8_AND_REFLECTED_CRITICAL_PAIRS_NON_AS_BY_ORIGINAL710_PA0_IDENTITY',
      'field_record':F.record,'complete_original_resultant':elimination,'fresh_original_source_sha256':spec['fresh_source_sha256'],'all710_original_columns_regenerated':True,
      'all495_original_unnormalized_equations_exact':True,'positive_weights_on_original710_columns':original_weights,'actual_target_P_scalar_unit':F.encode(unit),'all9_original_P_times_variable_layouts':True,
      'A0_denominator_is_unit':True,'post_and_reflected_post_products_are_units':True,'fresh_all65_positive_post_identities':old,'actual_post_A0_gates':post,
      'actual_finite_unit_witness':[point.p,point.k,point.tau],'fresh_original_coordinates_and_G6':coord,'reflected_minimal_k_polynomial':list(map(int,rg.coeffs())),
      'distinct_excluded_critical_coefficient_pairs':4,'remaining_possible_critical_coefficient_pair_bound':13860-4,
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['Fresh original RAW columns675 Q-products,33 original quartics,and2 actual additional original Pfaffians are independently specialized by a grouped-Horner coefficient evaluator. All710 integer unit normalizations are checked;the stored rational weights are converted back to ORIGINAL columns. Their identity holds on every one of495 original coefficient rows.',
        'All9 target layouts are checked and the original cubic P target differs from modelP by an exact nonzero field scalar. The originalA0 denominator is also a field unit. Thus every original candidate on the P-unit chart satisfies A0=0,despite the Q2 scalar pole in the old generic basis.',
        'The actual old post-kernel/Pm1 identities,all ratio gates,source normalizers and original-coordinate/G6 recognition specialize regularly in this field. These are replayed without the old Q2 cubic/A0 basis gate. Hence every candidate is NON-AS.',
        'The full resultant of Q2 and reciprocalL8 has only k1 and the irreducible quadratic3k2+4k-1;the linear fibre is S21-excluded. Both actual tau equations and unit leading coefficients give exactly2 points. Actual generator reflection gives2 more with a coprime minimal k polynomial. All4 lie in the explicit critical set with W*rhoW unit,so its remaining possible AS support has at most13856 coefficient pairs.'],
      'limits':['One critical cell and its reflection only. All other critical cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','No global sharp Q4 upper bound or new field-rank upper inference from finite zeros is used.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'critical Q2/reciprocalL8 original RAW replay mismatch'
