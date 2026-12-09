#!/usr/bin/env python3
"""Fresh original-source proof of generic tau24 PA0 and AS exclusion.

Independent of the native rref/Cramer implementation: verify graded span
equalities,each actual positive reduction step,and every integer residual
row. No full degree4 GB or finite-field upper bound is assumed.
"""
import argparse,hashlib,json,math,signal,time
from flint import fmpz_poly,nmod_mat
from sympy import isprime
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities,pencil_gates
from first_I_tau24_A0_probe import source_data,ep,up,Z,ONE
from first_I_cyclotomic_closed_point_lift import pivots
from exact_parameter_fraction import RF,ZERO
from replay_first_I_single_flag_exceptions import replay
from fixed_certificate_archive import write_new_archive

INPUT='research_inputs/first_I_tau24_graded_positive_discovery.json.gz'
CERT='certificates/first_I_tau24_graded_generic_exclusion.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second fresh tau24 positive-trace verification')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_tau24_graded_generic_exclusion_verify';scratch.mkdir(exist_ok=True)
    inp=archive(INPUT)
    for p,digest in inp['pinned_sources'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest
    sources,target,spec=source_data(scratch)
    priority=[7,1,5,8,6,2,4,0,3];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    mons4=[tuple(ix.count(j)for j in range(9))for ix in __import__('itertools').combinations_with_replacement(range(9),4)]
    def decode(q):return {tuple(m):RF.decode(c)for m,c in q}
    def clear(q):
        D=ONE
        for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
        nums={m:up(c.num)*(D//up(c.den))for m,c in q.items()if c};g=Z
        for p in nums.values():g=g.gcd(p)
        assert g;return {m:p//g for m,p in nums.items()},D,g
    Q=[]
    for i in range(15):
        q={}
        for j,c in sources[45*i].items():m=list(mons4[j]);m[0]-=2;assert min(m)>=0;q[tuple(m)]=RF(ep(c))
        Q.append(q)
    reports=[];coefficient_identities=0;zero_trace_steps=0
    def span(source,basis,label,prime,kval):
        nonlocal coefficient_identities
        r=len(source);assert r==len(basis)
        heads=[max(q,key=key)for q in basis];assert len(set(heads))==r
        for i,q in enumerate(basis):
            assert q[heads[i]]==RF(ep(ONE))
            assert all(q.get(h,ZERO)==(RF(ep(ONE))if i==j else ZERO)for j,h in enumerate(heads))
        Db=ONE
        for q in basis:
            for c in q.values():d=up(c.den);Db=Db//Db.gcd(d)*d
        nums=[{m:up(c.num)*(Db//up(c.den))for m,c in q.items()}for q in basis]
        monomials=sorted(set().union(*(set(q)for q in source+basis)))
        for q in source:
            Da=ONE
            for c in q.values():d=up(c.den);Da=Da//Da.gcd(d)*d
            a={m:up(c.num)*(Da//up(c.den))for m,c in q.items()}
            for m in monomials:
                assert Db*a.get(m,Z)==sum((a.get(h,Z)*row.get(m,Z)for h,row in zip(heads,nums)),Z),('exact graded span identity',label,m)
                coefficient_identities+=1
        values=[]
        for q in source:
            row=[]
            for m in monomials:
                c=q.get(m,ZERO);den=int(c.den(kval,0))%prime;assert den
                row.append(int(c.num(kval,0))%prime*pow(den,-1,prime)%prime)
            values.append(row)
        rank=nmod_mat(values,prime).rank();assert rank==r
        reports.append({'stage':label,'source_and_basis_dimension':r,'common_basis_denominator_degree':Db.degree(),
                        'full_polynomial_span_identity_count':len(source)*len(monomials),
                        'source_rank_witness':{'prime':prime,'k':kval,'rank':rank},
                        'proof':'Source rows are exactly in the displayed RREF span. Their nonzero rank witness and the independent RREF heads give equality of spans,hence basis membership in the original positive source span.'})
        print('PASS_FRESH_TAU24_GRADED_SPAN',label,r,'LCD',Db.degree(),'seconds',time.monotonic()-start,flush=True)
    basis=[decode(q)for q in inp['basis_stages'][0]['basis']]
    span(Q,basis,'Q2',1009,4)
    def positive_replay(poly,steps,G):
        nonlocal zero_trace_steps
        q=poly.copy();heads=[max(g,key=key)for g in G]
        for j,shift,encoded in steps:
            assert 0<=j<len(G);c=RF.decode(encoded);m=tuple(a+b for a,b in zip(heads[j],shift))
            assert q.get(m,ZERO)==c,('actual recorded reduction coefficient',j,m)
            q.pop(m,None)
            if not c:
                zero_trace_steps+=1
                continue
            for at,b in G[j].items():
                if at==heads[j]:continue
                mon=tuple(a+s for a,s in zip(at,shift));value=q.get(mon,ZERO)-c*b
                if value:q[mon]=value
                else:q.pop(mon,None)
            assert time.monotonic()-start<600
        return q
    for si,stage in enumerate(inp['positive_S_stages'],1):
        positive=[];heads=[max(g,key=key)for g in basis]
        for rec in stage['chosen_pairs']:
            i,j=rec['pair'];lc=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));shifts=[tuple(a-b for a,b in zip(lc,heads[h]))for h in[i,j]]
            q={tuple(a+s for a,s in zip(m,shifts[0])):c for m,c in basis[i].items()}
            for m,c in basis[j].items():
                mon=tuple(a+s for a,s in zip(m,shifts[1]));value=q.get(mon,ZERO)-c
                if value:q[mon]=value
                else:q.pop(mon,None)
            rem=positive_replay(q,rec['reduction_trace'],basis)
            assert rem==decode(rec['exact_residual']);positive.append(rem)
        fresh=[decode(q)for q in inp['basis_stages'][si]['basis']]
        span(positive,fresh,'cubic_S'if si==1 else'quartic_S',stage['prime'],stage['k'])
        basis+=fresh
    allres=inp['all_original_reduction_traces'];Pf={};steps_count=0
    for rec in allres['Pf']:
        index=rec['source'];q={mons4[i]:RF(ep(c))for i,c in sources[index].items()}
        rem=positive_replay(q,rec['trace'],basis);assert rem==decode(rec['residual']);Pf[index]=rem;steps_count+=len(rec['trace'])
        print('PASS_FRESH_ORIGINAL_PF_TAU24',index,'seconds',time.monotonic()-start,flush=True)
    q={mons4[i]:RF(ep(c))for i,c in target.items()}
    tr=positive_replay(q,allres['target_trace'],basis)
    assert tr==decode(allres['target_residual']);steps_count+=len(allres['target_trace'])
    membership=inp['residual_membership'];Dt,gt=None,None
    primitive_target,Dt,gt=clear(tr);selected=membership['selected_original_Pf_sources'];primitive=[]
    for index,scale in zip(selected,membership['primitive_column_scales']):
        assert index==scale['source'];col,D,g=clear(Pf[index]);primitive.append(col)
        assert list(map(int,D.coeffs()))==scale['denominator']and list(map(int,g.coeffs()))==scale['content']
    assert membership['primitive_target_scale']=={'denominator':list(map(int,Dt.coeffs())),'content':list(map(int,gt.coeffs()))}
    D=fmpz_poly(membership['common_solution_denominator']);Y=[fmpz_poly(a)for a in membership['primitive_solution_numerators']];assert D and len(Y)==len(selected)==33
    monomials=sorted(set(primitive_target).union(*(set(q)for q in primitive)));assert len(monomials)==62
    for m in monomials:assert sum((y*col.get(m,Z)for y,col in zip(Y,primitive)),Z)==D*primitive_target.get(m,Z),('all62 integer residual coefficients',m)
    for y,index,encoded in zip(Y,selected,membership['actual_original_residual_weights']):
        col,Dj,gj=clear(Pf[index]);assert RF(ep(y*Dj*gt),ep(D*gj*Dt))==RF.decode(encoded)
    primes=membership['CRT_primes'];assert len(set(primes))==len(primes)and all(isprime(p)for p in primes)
    modulus=math.prod(primes);assert modulus==int(membership['CRT_modulus'])and modulus>2*int(membership['Cauchy_Hadamard_integer_coefficient_bound'])
    # The final exact integer identities prove the membership independently
    # of how the Cramer coefficients were discovered;full grids need not be
    # rerun by this positive-identity verifier.
    model=json.loads((scratch/'source/work/5889_double_surface_conditional_model.json').read_text())
    extra=json.loads((scratch/'source/work/5894_double_surface_conditional_source_report.json').read_text())
    rows=json.loads((scratch/'source/work/5900_conditional_parameter_module.json').read_text())['targets']
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    old=replay(scratch/'all65');old.pop('seconds')
    point=Point(650,24,1009)
    for text in model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator']]:point.nonzero(text,'actual_original_source_unit_on_tau24')
    for rec,lit in zip(old['records'],exc['records']):
        for text in[rec['raw_P_normalizer'],rec['raw_m1_normalizer']]+[r['parameter_content']for r in rec['used_quadric_contents']]+[c['d']for c in lit['degree4_coefficients']]:point.nonzero(text,'actual_post_A0_unit_on_tau24')
    pencil=pencil_gates(point,eight,geom,exc,projective=True)
    coords=coordinate_identities(model,rows,eight,geom,[point])
    pins=[INPUT,'certificates/first_I_four_support_curves_generic_exclusion.json.gz',
          'certificates/first_I_Q2_global_uniform_rank.json.gz','certificates/first_I_reflected_curve_exclusion.json',
          'code/first_I_tau24_A0_probe.py','code/first_I_reflected_regular_points.py',
          'code/replay_first_I_single_flag_exceptions.py']
    report={'status':'ORIGINAL_TAU24_GENERIC_PA0_NECESSARY_AND_ALL_CANDIDATES_NON_AS',
        'fresh_original_source_sha256':spec['fresh_source_sha256'],
        'all_graded_span_equalities':reports,'full_graded_span_integer_coefficient_identity_count':coefficient_identities,
        'fresh_original_Pf_count':len(Pf),'fresh_original_target_degree4_coefficient_space':495,
        'positive_reduction_step_count':steps_count,'all62_integer_residual_rows_fresh':True,
        'exact_zero_reduction_steps_checked':zero_trace_steps,
        'reduced_residual_solution_denominator_degree':D.degree(),
        'Cramer_discovery_only':{'prime_count':len(primes),'coefficient_bound_bits':int(membership['Cauchy_Hadamard_integer_coefficient_bound']).bit_length(),
                                'modulus_bits':modulus.bit_length(),'full_grids_not_rerun_by_this_verifier':True},
        'fresh_post_A0_pencil':pencil,'fresh_original_coordinates_and_G6':coords,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
          'Fresh original tau24 integer sources provide the15 quadrics,35 Pfaffians and the actualPA0 target. The three displayed RREF families have exact reverse-span identities on every polynomial coefficient and nonzero source-rank witnesses. Thus all42 graded basis elements lie in the original quadratic ideal overQQ(k).',
          'Every recorded S-polynomial and original Pf/target reduction step is replayed against its actual current coefficient and original polynomial. This verifies the full degree4 coefficient identities,without assuming a degree4 Groebner basis or finite-field rank upper bound.',
          'All62 primitive residual integer equations hold exactly for the33 Pf weights with nonzero denominator. Algebraic composition with the fresh positive reduction and span identities proves originalPA0 membership overQQ(k). The final identity is independently valid regardless of the Cramer discovery method.',
          'All actual postA0 kernel/source/weight scalars and ratio coverage minors are nonzero at(650,24)mod1009,hence nonzero rational functions on the tau24 line. Fresh all65 identities and original coordinate/G6 recognition exclude every generic ratio and markerzero candidate.',
          'All denominators,rank and coverage scalars have explicit finite recipes and are nonzero rational functions. Thus only finitely many closed tau24 values remain. Together with the preceding four-curve theorem,the selected S21 chart has only a finite possible AS coefficient support.'],
        'limits':['Generic tau24 exclusion only;finite exceptional coefficients remain to be excluded or classified.','Only the selected first-form double-root/P-unit/S21 chart;other charts,AS sufficiency,isomorphisms and fullAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'generic tau24 original positive-trace replay mismatch'
