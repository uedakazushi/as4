#!/usr/bin/env python3
"""Generic AS exclusion on L2,L2-reciprocal,L21 and D4.

Regular433-column extension restores A0 even on the L2 quartic pole.
Local Cramer kernels plus intrinsic cubic upper bounds exclude three
curves. D4 uses its fresh Q[k] pencil/marker/Pf identities. Finite residue
witnesses establish nonzero rational functions on the irreducible graphs,
not all-closed exclusion of those curves.
"""
import argparse, hashlib, json, signal, time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT, archive, Point, coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_degree4_rank_syzygies import sources, MONS, minor_record
from first_I_intrinsic_cubic_kernel import witness as cubic_witness
from replay_first_I_single_flag_exceptions import replay
from verify_first_I_D4_closed_exclusion import compute as D4_compute
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_four_support_curves_generic_exclusion.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second four-curve generic AS stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_four_support_curves_generic_exclusion_verify';scratch.mkdir(exist_ok=True)
    spec,data=sources(scratch/'raw');parent=scratch/'raw/work'
    model=json.loads((parent/'5889_double_surface_conditional_model.json').read_text())
    extra=json.loads((parent/'5894_double_surface_conditional_source_report.json').read_text())
    rows=json.loads((parent/'5900_conditional_parameter_module.json').read_text())['targets']
    basis=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive'])
    pf=archive(spec['archive_sources'][5]['archive'])
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    _,gates,U=inputs(scratch);priority=basis['variable_priority']
    key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    LM=[max((tuple(m)for m,s in f),key=key)for f in basis['generators']]
    reducers={}
    for j,lm in enumerate(LM[:37]):
        for m in MONS[4]:
            if m not in reducers and all(a<=b for a,b in zip(lm,m)):
                reducers[m]=j,tuple(b-a for a,b in zip(lm,m))
    assert len(reducers)==429
    raw_scalars=model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator']]
    S=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    T=archive('research_inputs/first_I_A0_scalar_factors.json')['factors']
    scalars=S+gates+raw_scalars+[T[i]['polynomial']for i in[0,3,8,9]]
    coord_base=coordinate_identities(model,rows,eight,geom,[])
    scalars += [r['normalizer']for r in coord_base['fresh_raw_normalizers']]
    scalars += coord_base['A1_A2_images_only_m0_m1_coefficients']
    prior=archive('certificates/first_I_reflected_curves_all_closed.json.gz')
    scalars += [r['determinant']for r in prior['fresh_coordinate_determinants']]
    old=replay(scratch/'all65');old.pop('seconds')
    scalars += old['generic_structure']['cleared_relation_normalizers']
    records=[];points=[]
    graphs=[('L2','k*tau-2*k-2',[2,2],[0,1]),
            ('L2_reciprocal','2*k-tau+2',[2,2],[1]),
            ('L21','k^2+k*tau-6*k+1',[-1,6,-1],[0,1])]
    for label,H,A,B in graphs:
        found=None;failures=[]
        for prime in[1009,1013,1019]:
            for kval in range(4,35):
                av=sum(a*pow(kval,i,prime)for i,a in enumerate(A))%prime
                bv=sum(a*pow(kval,i,prime)for i,a in enumerate(B))%prime
                if not bv:continue
                tau=av*pow(bv,-1,prime)%prime;p=Point(kval,tau,prime)
                assert not p.scalar(H)
                if not all(p.scalar(s)for s in scalars):continue
                try:
                    G=[]
                    for j,f in enumerate(basis['generators'][:37]):
                        dd={tuple(m):p.scalar(s)for m,s in f}
                        lc=p.nonzero(dict((tuple(m),s)for m,s in f)[LM[j]],'first37_leading')
                        il=pow(lc,-1,prime);G.append({m:c*il%prime for m,c in dd.items()if c})
                    columns=[]
                    for m in sorted(reducers,key=key,reverse=True):
                        j,shift=reducers[m]
                        columns.append({tuple(a+b for a,b in zip(mm,shift)):c for mm,c in G[j].items()})
                    lower=0
                    for relation in literal['completed_relations']:
                        dd={}
                        for j,shift,c in relation['lower_generator_coefficients']:
                            assert j<37;co=p.fraction(c,'actual_lower_denominator');lower+=1
                            for mm,v in G[j].items():
                                mon=tuple(a+b for a,b in zip(mm,shift));dd[mon]=(dd.get(mon,0)+co*v)%prime
                        columns.append({m:c for m,c in dd.items()if c})
                    Z=nmod_mat([[dd.get(m,0)for dd in columns]for m in MONS[4]],prime)
                    frame=minor_record(Z,prime)
                    if frame['rank']!=433:failures.append([prime,kval,tau,'frame_rank',frame['rank']]);continue
                    D=p.nonzero(pf['common_denominator'],'original_Pf_D')
                    cubic=cubic_witness(p,geom)
                    if cubic['status']!='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':
                        failures.append([prime,kval,tau,'cubic',cubic]);continue
                except AssertionError as e:
                    failures.append([prime,kval,tau,str(e)]);continue
                found={'curve':H,'graph_tau_numerator':A,'graph_tau_denominator':B,
                       'witness':{'prime':prime,'k':kval,'tau':tau},'regular433_frame_minor':frame,
                       'actual_lower_denominator_count':lower,'original_Pf_D':D,
                       'local_Cramer_cubic_minors':cubic,
                       'finite_exception_recipe':[
                         'Zeros of the graph denominator and the actual source,coordinate,pencil and four-factor cubic scalars listed by this certificate.',
                         'Zeros of the first37 leading coefficients,the115 lower coefficient denominators and the original PfD,after substitution of the exact graph.',
                         'Zeros of the selected433-frame determinant and the Cramer pencil/cubic determinants,with all denominators cleared;their recipes use the recorded rows/columns and original source formulas.']}
                points.append(p);break
            if found:break
        assert found,('bounded generic curve search failed',label,failures)
        found['label']=label;records.append(found)
        print('PASS_GENERIC_SUPPORT_CURVE',label,found['witness'],'frame',frame['determinant_modp'],
              'seconds',time.monotonic()-start,flush=True)
    coords=coordinate_identities(model,rows,eight,geom,points)
    d4=archive('certificates/first_I_D4_closed_exclusion.json.gz')
    assert D4_compute(d4['certificate'])==d4
    # Every D4 source/kernel/marker equality was checked over Q[k],before
    # either field was used; the first case witnesses all needed nonzero
    # rational functions in Q(k),not just units of one finite number field.
    d4_generic={'curve':'k^4-k^3*tau+2*k^3-6*k^2-k*tau+2*k+1',
                'graph_tau_numerator':[1,2,-6,2,1],'graph_tau_denominator':[0,1,0,1],
                'all_global_Qk_identities_fresh':True,'nonzero_function_witness':d4['cases'][0],
                'finite_exception_recipe':'Zeros of all source/coordinate/normalization scalars,the actual A0 gates,three root leading coefficients/differences,the quotient Sylvester determinant,the rank minors of the displayed polynomial kernel/linear matrices,and the originalPf0 at the displayed necessary point;all recipes are in the fixed D4 certificate and the first-case witness.'}
    pins=['certificates/first_I_regular_quartic_frame.json',
          'certificates/first_I_Q2_global_uniform_rank.json.gz','certificates/first_I_Q3_reduced_open_rank.json.gz',
          'certificates/first_I_intrinsic_cubic_bound.json.gz',
          'certificates/first_I_three_root_projective_uniform_ranks.json.gz',
          'certificates/first_I_D4_closed_exclusion.json.gz',
          'certificates/first_I_global_AS_coefficient_support.json.gz',
          'code/first_I_intrinsic_cubic_kernel.py','code/verify_first_I_D4_closed_exclusion.py']
    report={'status':'FOUR_OF_FIVE_REMAINING_SUPPORT_CURVES_GENERICALLY_NON_AS',
            'records':records,'D4_generic':d4_generic,'fresh_original_coordinates_and_G6':coords,
            'fresh_original_source_sha256':spec['fresh_source_sha256'],
            'all_actual_generic_scalars':scalars,
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':[
              'All four curves are absolutely irreducible rational graphs. Each good-prime nonzero scalar/minor is a nonzero rational function on its entire graph,by Gauss lemma;it can vanish at only finitely many closed graph parameters.',
              'On the first three graphs,the first37 monic generators and lower combinations are regular generically. The accepted generic Pf residual lies in the regular433-column frame over the ambient fraction field;its augmented434-minors vanish identically. A selected433-minor is nonzero on each graph,so originalA0 extends to its function field even on the L2 quartic pole.',
              'GlobalQ2 and reduced-openQ3 certify first37 membership. Local Cramer frames have actual pencil ranks5/5/4 and cubic lower minors9/9/16. The intrinsic common-point/line upper bounds therefore force P into the quadratic ideal in all three ratio kernels. Other ratios and markerzero reduce to the fixedG6 exclusion.',
              'D4 uses its separate exactQ[k] positive pencil,all28 minors,polynomial kernels and positive marker flags. Their nonzero rank/Sylvester/Pf witnesses at the first old field point prove that the same rational functions are nonzero on the D4 graph. Thus the entire function-field proof excludes its generic AS candidates.',
              'Every operation has an explicit finite list of scalar or determinant recipes. Excluding their finitely many zeros gives all-closed AS exclusion on a nonempty open subset of each of these four curves. Combined with the five-curve support theorem,the global AS coefficient support is contained in tau24 plus an explicit finite union of exceptional zero sets.'],
            'limits':['Generic curve exclusion only;the recorded finite exceptions are not yet all AS-excluded.','The tau24 generic originalA0 problem remains open;other charts and fullAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'four-support-curve generic certificate mismatch'
