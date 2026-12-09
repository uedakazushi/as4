#!/usr/bin/env python3
"""Discover the finite tau24 gates and screen original466/local cubic witnesses.

This is discovery,not a closed AS theorem. Native rref denominators and
all row contents give an over-cover; exact inverse controls and proof
integration remain required. Finite zeros are never lifted to char0.
"""
import json,math,signal,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,nmod_poly,nmod_mat
from sympy import primerange
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_degree4_rank_syzygies import sources,matrix_at,minor_record
from first_I_three_roots_unit_frames import inputs
from first_I_intrinsic_cubic_kernel import witness


def run():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second tau24 finite-field screen')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_tau24_exception_field_screen_complete_support';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed screen'
    inp=archive('research_inputs/first_I_tau24_graded_positive_discovery.json.gz');qc=fmpq_mpoly_ctx.get(('k','tau'))
    def sub(text):
        d={}
        for(a,b),c in fmpq_mpoly(text,qc).to_dict().items():d[int(a)]=d.get(int(a),0)+c*24**int(b)
        f=fmpq_poly([d.get(i,0)for i in range(max(d,default=0)+1)]);D=math.lcm(*(int(c.denominator)for c in f.coeffs()))if f else 1
        return fmpz_poly([int(c*D)for c in f.coeffs()])
    S=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    excluded=[sub(s)for s in S]+[fmpz_poly([1,1,1])]
    for text in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]:
        f=sub(text);excluded += [f,fmpz_poly(list(reversed(f.coeffs())))]
    candidates={};controls=[]
    def add(label,p):
        assert p,('identically-zero supposed gate',label)
        c,ff=p.factor();product=fmpz_poly([c]);record=[]
        for f,e in ff:
            product*=f**e;drop=any(not q%f for q in excluded)
            record.append({'polynomial':list(map(int,f.coeffs())),'exponent':int(e),'already_excluded':drop})
            if not drop:
                candidates.setdefault(tuple(map(int,f.coeffs())),{'degree':f.degree(),'origins':[]})['origins'].append(label)
        assert product==p;controls.append({'label':label,'polynomial':list(map(int,p.coeffs())),'factors':record})
    for stage in inp['basis_stages']:
        add(stage['label']+'_native_den',fmpz_poly(stage['native_denominator']))
        for i,row in enumerate(stage['row_clears']):
            add(stage['label']+'_source_content_'+str(i),fmpz_poly(row['content']))
            add(stage['label']+'_source_denominator_'+str(i),fmpz_poly(row['denominator']))
    for i,w in enumerate(inp['residual_membership']['actual_original_residual_weights']):add('actual_Pf_weight_'+str(i),sub(w[1]))
    # The generic support certificate includes actual old kernel minors,
    # not merely target/source normalizers. Its tau24 factor occurs only
    # in the old A0 gate,which is replaced by the new positive identity.
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz')
    for r in support['squarefree_AS_necessary_support']:
        if r['polynomial']=='tau - 24':
            assert r['origins']==['pencil_and_A0_gate_21']
            continue
        add('complete_original_post_support_'+r['polynomial'],sub(r['polynomial']))
    _,gates,U=inputs(scratch)
    for i,s in enumerate(gates):add('projective_pencil_gate_'+str(i),sub(s))
    old=archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities'];lit=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    for ri,(r,l)in enumerate(zip(old['records'],lit['records'])):
        for i,s in enumerate([r['raw_P_normalizer'],r['raw_m1_normalizer']]+[q['parameter_content']for q in r['used_quadric_contents']]+[c['d']for c in l['degree4_coefficients']]):add('post_kernel_'+str(ri)+'_'+str(i),sub(s))
    spec,data=sources(scratch/'raw');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    fields=[]
    for index,(coeffs,info)in enumerate(sorted(candidates.items(),key=lambda r:(r[1]['degree'],r[0]))):
        g=fmpz_poly(list(coeffs));records=[];found=None;attempts=0
        for p in primerange(1009,2000):
            if not int(g.leading_coefficient())%p:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in nmod_poly(g.coeffs(),p).factor()[1]if h.degree()==1)
            for kval in roots:
                point=Point(kval,24,p)
                if not all(point.scalar(s)for s in S):continue
                M=matrix_at(data,kval,24,p,708);rank=M.rank();assert rank<=466
                attempts+=1;r={'prime':int(p),'k':kval,'source708_rank_modp':rank}
                if rank==466:
                    r['source466_minor']=minor_record(M,p)
                    try:r['intrinsic_cubic']=witness(point,geom)
                    except AssertionError as e:r['intrinsic_cubic']={'status':'PENCIL_DEGENERATE_REQUIRES_OTHER_FRAME','error':str(e)}
                    r['zero_pencil_gates']=[i for i,s in enumerate(gates)if not point.scalar(s)]
                    found=r;break
                records.append(r)
                if attempts>=4:break
            if found or attempts>=4:break
        fields.append({'field_polynomial':list(coeffs),'degree':info['degree'],'origins':info['origins'],
                       'witness':found,'failed_rank_samples':records})
        print('TAU24_FINITE_GATE_SCREEN',index,'degree',info['degree'],'source466',bool(found),
              'kernel',found['intrinsic_cubic']['status']if found else'RANK_DROP',
              'zero_gates',found['zero_pencil_gates']if found else[],
              'seconds',time.monotonic()-start,flush=True)
    report={'status':'DISCOVERY_ONLY_TAU24_FINITE_GATE_FIELDS_SCREEN','controls':controls,'records':fields,
            'field_count':len(fields),'coefficient_pair_count':sum(r['degree']for r in fields),
            'fresh_source_sha256':spec['fresh_source_sha256'],
            'limits':['Inverse denominator controls and all original normalization gates still need proof integration.','No zero residue is used to assert a characteristic-zero zero. No closed AS theorem adopted by this screen.']}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],len(fields),'fields',report['coefficient_pair_count'],'pairs','seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
