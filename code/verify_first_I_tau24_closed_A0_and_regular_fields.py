#!/usr/bin/env python3
"""Close the tau24 A0 implication and isolate its six small AS fields.

Exact univariate factorization covers every inverse-map and post-A0 pole.
Fresh original466 minors extend A0 across all35 control fields by the
uniform augmented466 bound. Intrinsic cubic/Pf witnesses exclude29 fields.
Finite nonzero residues prove field units; finite zeros prove no identity.
"""
import argparse,hashlib,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_degree4_rank_syzygies import sources,matrix_at
from first_I_three_roots_unit_frames import inputs
from first_I_uniform_cubic_rank import Units
from first_I_intrinsic_cubic_kernel import witness as cubic_witness
from first_I_second_root_pf_point import witness as point_witness
from verify_first_I_reflected_curves_all_closed import integer,QC
from replay_first_I_single_flag_exceptions import replay
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_tau24_closed_A0_and_regular_fields.json.gz'
DISC='research_inputs/first_I_tau24_complete_exception_fields.json.gz'


def substitute(text):
    dd={}
    for(a,b),c in fmpq_mpoly(text,QC).to_dict().items():dd[int(a)]=dd.get(int(a),0)+c*24**int(b)
    D=math.lcm(*(int(c.denominator)for c in dd.values()))if dd else 1
    return fmpz_poly([int(dd.get(i,0)*D)for i in range(max(dd,default=0)+1)])


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second tau24 closed-A0 gate')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_tau24_closed_A0_and_regular_fields_verify';scratch.mkdir(exist_ok=True)
    discovery=archive(DISC)
    for path,digest in discovery['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    inverse=archive('certificates/first_I_tau24_inverse_denominator_controls.json.gz')
    Stexts=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    S=Units(Stexts);excluded=[substitute(s)for s in Stexts]+[fmpz_poly([1,1,1])]
    for text in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]:
        f=substitute(text);excluded += [f,fmpz_poly(list(reversed(f.coeffs())))]
    candidate=set();controls=[]
    def add(label,p):
        assert p,('identically-zero alleged gate',label)
        c,factors=p.factor();product=fmpz_poly([c]);ff=[]
        for f,e in factors:
            product*=f**e;drop=any(q and not q%f for q in excluded)
            ff.append({'polynomial':list(map(int,f.coeffs())),'exponent':int(e),'already_excluded':drop})
            if not drop:candidate.add(tuple(map(int,f.coeffs())))
        assert product==p
        controls.append({'label':label,'polynomial':list(map(int,p.coeffs())),'factors':ff})
    for r in inverse['polynomial_controls']:add(r['label'],fmpz_poly(r['polynomial']))
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz')
    bypass=[]
    for r in support['squarefree_AS_necessary_support']:
        if r['polynomial']=='tau - 24':
            assert r['origins']==['pencil_and_A0_gate_21'];bypass.append(r);continue
        add('complete_original_post_support_'+r['polynomial'],substitute(r['polynomial']))
    assert len(bypass)==1 and len(support['squarefree_AS_necessary_support'])==33
    _,gates,U=inputs(scratch)
    for i,s in enumerate(gates):add('projective_pencil_gate_'+str(i),substitute(s))
    old=archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    for ri,(r,l)in enumerate(zip(old['records'],literal['records'])):
        for i,s in enumerate([r['raw_P_normalizer'],r['raw_m1_normalizer']]+[q['parameter_content']for q in r['used_quadric_contents']]+[c['d']for c in l['degree4_coefficients']]):
            add('post_kernel_'+str(ri)+'_'+str(i),substitute(s))
    records=discovery['records'];assert len(records)==35 and sum(r['degree']for r in records)==447
    assert candidate=={tuple(r['field_polynomial'])for r in records},'incomplete original-source/whole-post-support inventory'
    spec,data=sources(scratch/'raw');assert spec['fresh_source_sha256']==discovery['fresh_source_sha256']
    parent=scratch/'raw/work'
    model=json.loads((parent/'5889_double_surface_conditional_model.json').read_text())
    extra=json.loads((parent/'5894_double_surface_conditional_source_report.json').read_text())
    rows=json.loads((parent/'5900_conditional_parameter_module.json').read_text())['targets']
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    fresh=replay(scratch/'all65');fresh.pop('seconds');assert fresh==old
    coord=coordinate_identities(model,rows,eight,geom,[])
    normalization=(model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator'],geom['coordinate_D'],'12*k*(k-1)']+
        [r['normalizer']for r in coord['fresh_raw_normalizers']]+coord['A1_A2_images_only_m0_m1_coefficients']+
        fresh['generic_structure']['cleared_relation_normalizers'])
    prior=archive('certificates/first_I_reflected_curves_all_closed.json.gz')
    normalization += [r['determinant']for r in prior['fresh_coordinate_determinants']]
    units=[]
    for s in normalization:
        u=S.test(integer(fmpq_mpoly(s,QC)));assert u is not None,('not globally S21 unit',s)
        units.append({'polynomial':s,'S21_unit':u})
    result=[];points=[];excluded_degree=0;remaining=[]
    for index,r in enumerate(records):
        g=fmpz_poly(r['field_polynomial']);assert g.degree()==r['degree']
        c,ff=g.factor();assert len(ff)==1 and ff[0][0]==g and ff[0][1]==1
        assert all(substitute(s)%g for s in Stexts),'alleged control field outside S21'
        w=r['witness'];p,k=w['prime'],w['k'];assert int(g.leading_coefficient())%p and int(g(k))%p==0
        point=Point(k,24,p);assert all(point.scalar(s)for s in Stexts)
        M=matrix_at(data,k,24,p,708);mr=w['source466_minor'];assert mr['rank']==466
        assert len(mr['rows'])==len(mr['columns'])==466
        delta=int(nmod_mat([[M[i,j]for j in mr['columns']]for i in mr['rows']],p).det())
        assert delta and delta==mr['determinant_modp']
        zero_gates=[i for i,s in enumerate(gates[3:],3)if not substitute(s)%g]
        item={'field_index':index,'field_polynomial':r['field_polynomial'],'degree':r['degree'],
            'prime':p,'k':k,'fresh_source466_minor':mr,'critical_pencil_gates_zero_in_field':zero_gates,
            'A0_status':'ALL_EMBEDDINGS_ORIGINAL_PA0_BY_UNIFORM_AUGMENTED466_UPPER_BOUND'}
        if not zero_gates:
            cubic=cubic_witness(point,geom)
            if cubic['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':
                item.update(AS_status='ALL_EMBEDDINGS_NON_AS_INTRINSIC_THREE_CUBIC_KERNELS',cubic=cubic);excluded_degree+=g.degree()
            else:
                assert g.degree()==9 and cubic['status']=='CUBIC_RANK_WITNESS_MISSING' and cubic['root']==1
                others=cubic_witness(point,geom,(0,2));pf=point_witness(point,geom,model,eight)
                assert pf['status']=='ORIGINAL_BORDER_PF_NONZERO_AT_NECESSARY_MARKER_POINT',pf
                item.update(AS_status='ALL_EMBEDDINGS_NON_AS_SECOND_ROOT_POSITIVE_POINT_AND_ORIGINAL_PF',cubic_other_roots=others,second_root=pf);excluded_degree+=g.degree()
        else:
            item['AS_status']='UNRESOLVED_SMALL_CLOSED_PENCIL_FIELD';remaining.append({'field_index':index,'field_polynomial':r['field_polynomial'],'degree':r['degree'],'zero_gates':zero_gates})
        result.append(item);points.append(point)
        print('PASS_TAU24_CLOSED_FIELD',index,'degree',g.degree(),item['AS_status'],'seconds',time.monotonic()-start,flush=True)
    assert len(remaining)==6 and sum(r['degree']for r in remaining)==21 and excluded_degree==426
    coords=coordinate_identities(model,rows,eight,geom,points)
    pins=[DISC,'certificates/first_I_tau24_inverse_denominator_controls.json.gz',
        'certificates/first_I_tau24_graded_generic_exclusion.json.gz','certificates/first_I_tau24_quartic_upper_bound.json.gz',
        'certificates/first_I_intrinsic_cubic_bound.json.gz','certificates/first_I_three_root_projective_uniform_ranks.json.gz',
        'certificates/first_I_pencil_exception_support.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz',
        'certificates/first_I_reflected_curves_all_closed.json.gz','code/first_I_intrinsic_cubic_kernel.py','code/first_I_second_root_pf_point.py']
    report={'status':'TAU24_ALL_AS_CANDIDATES_A0_AND_AS_SUPPORT_ONLY_SIX_FIELDS_21_PAIRS',
        'fresh_original_source_sha256':spec['fresh_source_sha256'],'fresh_factorized_controls':controls,
        'only_old_A0_tau24_gate_bypassed':bypass,'all_original_and_coordinate_normalizers_S21_units':units,
        'fresh_positive_pencil_and_all65_rows':fresh,'fresh_original_coordinates_and_G6':coords,
        'control_field_count':35,'control_pair_count':447,'AS_excluded_field_count':29,'AS_excluded_pair_count':426,
        'records':result,'remaining_fields':remaining,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'Inverse-map polynomial identities and positive traces give originalPA0 membership outside the explicitly factored controls. All additional post-A0 scalars are covered by the complete original33 support inventory;its identically zero tau24 factor belongs only to the obsolete A0 gate.',
            'Every non-excluded control root lies in one of35 irreducible Q[k] fields. A fresh original466 minor is nonzero modulo a good prime at a root of its full-degree irreducible polynomial,so that minor is nonzero in the characteristic-zero field and at every embedding.',
            'The all-closed augmented708+PA0 upper bound466 then forces originalPA0 into the original708 source span at every embedding. The actual50 primitive normalizers and all coordinates are S21 units. P invertible forces A0. Previously excluded cyclotomic/Pf curves contribute no AS candidates.',
            'In28 regular fields all collision,H4,H6,D4 gates are field units. Global support and projective uniform ranks cover all ratios including infinity;local Cramer cubic minors meet the exact point/line upper bounds9/9/16. Thus P lies in each ratio quadratic ideal. Generic ratios and markerzero reduce to the fixedG6 exclusion.',
            'In the degree9 field the first and third ratios use the same cubic argument. At the second ratio,the universal common point bounds binary restriction rank by2;two positive Cramer linear relations force a unique marker point where an original border Pfaffian is nonzero. This excludes all embeddings without assuming cubic rank9.',
            'Outside the35 fields,the complete post-A0 inventory is nonzero and the original positive identities exclude AS. Exactly six small fields of total degree21 remain;no exclusion is asserted for them here.'],
        'limits':['The six small tau24 fields remain open.','The29/426 census here is for this tau24 control inventory;no disjointness from the earlier39/7906 census is asserted.','Other finite-support points,other charts,AS sufficiency and full classification remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'tau24 closed-A0 replay mismatch'
