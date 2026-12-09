#!/usr/bin/env python3
"""AS coefficient support: five explicit curves plus a finite set.

All actual gates of the original generic proof, old positive kernels and
identities are accounted for. The two Pf curves and cyclotomic branch are
already all-closed AS-excluded. Actual generator reflection then intersects
the remaining squarefree33-factor support with its reciprocal support.
"""
import argparse, hashlib, json, math, signal, subprocess, sys, time
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpz_mpoly
from first_I_reflected_regular_points import ROOT, archive, prepare, coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_uniform_cubic_rank import Units, generate
from first_I_A0_scalar_factors import compute as scalar_inventory
from replay_first_I_single_flag_exceptions import replay
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_global_AS_coefficient_support.json.gz'
QC=fmpq_mpoly_ctx.get(('k','tau'))


def integer(q):
    D=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1
    return PC.from_dict({e:int(c*D)for e,c in q.to_dict().items()})


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second global AS-support stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_global_AS_coefficient_support_verify';scratch.mkdir(exist_ok=True)
    _,gates,U=inputs(scratch);Stexts=generate(scratch/'S21')['S21_factors'];S=Units(Stexts)
    inventory=scalar_inventory(scratch/'inventory')
    assert inventory==archive('research_inputs/first_I_A0_scalar_factors.json')
    drop=[fmpz_mpoly(inventory['factors'][i]['polynomial'],PC)for i in [16,17,18]]
    spec=prepare(scratch/'raw');raw=scratch/'raw/work'
    model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text())
    extra=json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text())
    rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets']
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    old=replay(scratch/'all65');old.pop('seconds')
    assert old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    coord=coordinate_identities(model,rows,eight,geom,[])
    candidates={};bindings=[]
    def add(label,text):
        p=integer(fmpq_mpoly(text,QC));assert p,('zero gate',label)
        content,ff=p.factor();prod=PC.constant(int(content));used=[]
        for f,e in ff:
            prod*=f**e
            if S.test(f)is not None:kind='S21_domain_unit'
            elif f in drop:kind='whole_curve_already_AS_excluded'
            else:
                kind='remaining_support'
                candidates.setdefault(str(f),{'polynomial':str(f),'degrees':list(map(int,f.degrees())),
                                             'origins':[]})['origins'].append(label)
            used.append({'polynomial':str(f),'exponent':int(e),'role':kind})
        assert prod==p
        bindings.append({'label':label,'actual_scalar':text,'integer_polynomial':str(p),
                         'integer_content':str(content),'factorization':used})
    for i,f in enumerate(U.atoms):add('pencil_and_A0_gate_'+str(i),str(f))
    for i,s in enumerate(model['parameter_contents']+extra['extra_parameter_contents']+
                         [model['embedding_common_denominator'],geom['coordinate_D']]):
        add('original_source_normalizer_'+str(i),s)
    for r in coord['fresh_raw_normalizers']:add('adapted_source_'+r['source'],r['normalizer'])
    for i,s in enumerate(coord['A1_A2_images_only_m0_m1_coefficients']):add('adapted_marker_'+str(i),s)
    for i,s in enumerate(old['generic_structure']['cleared_relation_normalizers']):add('positive_pencil_'+str(i),s)
    prior=archive('certificates/first_I_reflected_curves_all_closed.json.gz')
    # These are global polynomial determinant identities; their original
    # verification used no F equation. Bind their exact fixed recipes.
    for r in prior['fresh_coordinate_determinants']:add('coordinate_determinant_'+r['map'],r['determinant'])
    atlas=archive('research_inputs/first_I_two_marker_identity_atlas_discovery.json.gz')
    def det(A):
        if len(A)==1:return A[0][0]
        return sum(((-1)**j*A[0][j]*det([row[:j]+row[j+1:]for row in A[1:]])for j in range(len(A))),QC.constant(0))
    for ri,(r,lit)in enumerate(zip(old['records'],literal['records'])):
        n=lit['kernel_dimension'];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(n))+('k','tau'))
        images=[fmpq_mpoly(s,ctx)for s in lit['kernel_images']]
        mat=[[QC.from_dict({e[-2:]:c for e,c in p.to_dict().items()
                           if e[:n]==tuple(int(i==j)for i in range(n))})for j in range(n)]for p in images]
        selected=atlas['records'][ri]['spanning_minor']['rows']if ri<2 else [3,4,5,6]
        minor=det([mat[i]for i in selected]);assert minor
        if ri<2:assert str(minor)==atlas['records'][ri]['spanning_minor']['minor']
        else:assert str(minor)==prior['third_actual_kernel_minor']['minor']
        add('actual_old_kernel_minor_'+str(ri),str(minor))
        add('root'+str(ri)+'_raw_P',r['raw_P_normalizer'])
        add('root'+str(ri)+'_raw_marker',r['raw_m1_normalizer'])
        for q in r['used_quadric_contents']:add('root'+str(ri)+'_Q'+str(q['Q_index']),q['parameter_content'])
        for i,c in enumerate(lit['degree4_coefficients']):add('root'+str(ri)+'_weight_den_'+str(i),c['d'])
    for i,r in enumerate(archive('research_inputs/first_I_quartic_frame_determinant.json')['residual_factorization']['factors']):
        add('C4_residual_'+str(i),r['polynomial'])
    assert len(candidates)==33
    def reflected(f):
        d=int(f.degrees()[0]);r=PC.from_dict({(d-a,b):c for(a,b),c in f.to_dict().items()})
        if r.degrees()==(0,0):
            assert r
            return PC.constant(1)
        content,ff=r.factor();assert len(ff)==1 and ff[0][1]==1
        return ff[0][0]
    for s in Stexts:assert S.test(reflected(fmpz_mpoly(s,PC)))is not None
    reflected_rows=[];common=[];finite=[]
    for text,r in candidates.items():
        f=fmpz_mpoly(text,PC);other=reflected(f)
        reflected_rows.append({'polynomial':text,'reciprocal_primitive_factor':str(other)})
        if str(other)in candidates:common.append(text)
        else:finite.append(text)
    k,t=PC.gens()
    expected={str(t-24),str(k*t-2*k-2),str(2*k-t+2),
              str(k**4-k**3*t+2*k**3-6*k*k-k*t+2*k+1),str(k*k+k*t-6*k+1)}
    # Canonical factors may have the opposite primitive sign.
    expected={str(p.factor()[1][0][0])for p in map(lambda s:fmpz_mpoly(s,PC),expected)}
    assert set(common)==expected and len(finite)==28
    a=sum(candidates[s]['degrees'][0]for s in finite);b=sum(candidates[s]['degrees'][1]for s in finite)
    assert(a,b)==(277,152)
    # Explicitly check every residual factor pair; no product expansion or
    # heuristic sampled gcd is used.
    finite_ref={str(reflected(fmpz_mpoly(s,PC)))for s in finite}
    assert not set(finite)&finite_ref
    transport_folder=scratch/'reflection';transport_folder.mkdir(exist_ok=True)
    (transport_folder/'work').mkdir(exist_ok=True)
    for name in['code','research_inputs']:
        p=transport_folder/name
        if not p.exists():p.symlink_to(ROOT/name,target_is_directory=True)
    transport_source=ROOT/'research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py'
    with(transport_folder/'positive.out').open('w')as out:
        subprocess.run([sys.executable,str(transport_source)],cwd=transport_folder,stdout=out,
                       stderr=subprocess.STDOUT,check=True,timeout=120)
    transport=json.loads((transport_folder/'work/6680_original_reflection_full_transport.json').read_text());transport.pop('seconds')
    assert transport==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_global_reflection']
    pins=['certificates/first_I_reflected_curves_all_closed.json.gz',
          'certificates/first_I_cyclotomic_all_closed_A0.json.gz',
          'certificates/first_I_Q2_global_uniform_rank.json.gz','certificates/first_I_Q3_global_uniform_rank.json.gz',
          'certificates/first_I_three_root_projective_uniform_ranks.json.gz',
          'certificates/first_I_pencil_exception_support.json.gz',
          'research_inputs/first_I_A0_scalar_factors.json','research_inputs/first_I_quartic_frame_determinant.json',
          'research_inputs/first_I_two_marker_identity_atlas_discovery.json.gz',
          'research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz',
          str(transport_source.relative_to(ROOT)),'code/first_I_three_roots_unit_frames.py',
          'code/replay_first_I_single_flag_exceptions.py']
    report={'status':'ALL_S21_AS_COEFFICIENTS_LIE_ON_FIVE_EXPLICIT_CURVES_OR_EXPLICIT_FINITE_SET',
            'fresh_original_source_sha256':spec['fresh_source_sha256'],
            'all_actual_gate_bindings':bindings,'squarefree_AS_necessary_support':list(candidates.values()),
            'primitive_reciprocal_factors':reflected_rows,'common_curve_factors':common,
            'finite_residual_factored_polynomial':finite,'finite_residual_bidegree':[a,b],
            'finite_set_definition':'V(product(finite_residual_factors),product(their primitive reciprocal factors)) intersect S21',
            'finite_set_coefficient_pair_bound':2*a*b,'fresh_global_generator_reflection':transport,
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':[
              'An AS candidate cannot lie on either Pf denominator curve or the cyclotomic branch,by the accepted all-closed exclusions. All other original source,pencil,coordinate,A0,C4,kernel-frame and old-positive-identity gates have been factored from actual scalar recipes.',
              'Outside the33-factor support,all actual gates are units. GlobalQ2/Q3,the original positive Pf/quartic identities force A0. The projective pencil has only three known roots,their actual old frames span,and each freshly replayed positive quartic forces P*m1=0. The marker-zero part is the fixedG6 kernel,which is AS-excluded.',
              'Thus AS implies the33-factor product vanishes. The actual generator reflection preserves S21,P-unit,rank and AS,so its reciprocal product also vanishes.',
              'Exactly five primitive factors occur in both products:tau24,L2,its reciprocal,D4,L21. The two remaining28-factor products have no common irreducible factor and bidegrees277/152.',
              'Consequently the remaining coefficient pairs lie on the five stated curves or their explicit zero-dimensional intersection E. Bihomogeneous Bezout bounds E by2*277*152=84208 coefficient pairs,including multiplicities before restriction to S21.'],
            'limits':['This is a necessary coefficient support for the selected first-form double-root/P-unit chart,not AS sufficiency or classification of all candidate algebras.','The five curves and finite set are not yet AS-excluded;other charts and fullAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'finite_bound',2*a*b,'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'global AS coefficient support certificate mismatch'
