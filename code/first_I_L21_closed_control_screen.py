#!/usr/bin/env python3
"""Complete finite controls for a new closed-L21 extension,discovery only.

Actual positive basis/row/trace denominators plus every original post-A0
gate are factored exactly. Every finite residue is only a lower witness.
"""
import hashlib,json,signal,time
from flint import fmpz_poly,nmod_poly
from sympy import primerange
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_graph_positive_quartic_basis import specialized_generators
from first_I_tau24_A0_probe import up
from first_I_degree4_rank_syzygies import sources,matrix_at,minor_record
from first_I_intrinsic_cubic_kernel import witness as cubic_witness
from first_I_three_roots_unit_frames import inputs
from exact_parameter_fraction import RF,PC


def control_inventory():
    A,B,text,G,priority,key,literal=specialized_generators('L21')
    basis=archive('research_inputs/first_I_graph_positive_quartic_L21.json.gz')
    Stexts=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    excluded=[up(text(s).num)for s in Stexts]+[fmpz_poly([1,1,1]),up(text('tau-24').num),up(text('k*tau-2*k-2').num),up(text('2*k-tau+2').num)]
    for s in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]:
        f=RF.decode([s,'1']);d=int(f.num.degrees()[0]);reflected=PC.from_dict({(d-a,b):c for(a,b),c in f.num.to_dict().items()})
        excluded += [up(text(s).num),up(text(str(reflected)).num)]
    controls={};candidates={}
    def add(label,p):
        assert p,('identically zero L21 gate',label)
        key=tuple(map(int,p.coeffs()))
        if key in controls:controls[key]['origins'].append(label);return
        c,ff=p.factor();product=fmpz_poly([c]);factors=[]
        for f,e in ff:
            product*=f**e;drop=any(q and not q%f for q in excluded)
            factors.append({'polynomial':list(map(int,f.coeffs())),'exponent':int(e),'already_excluded':drop})
            if not drop:candidates.setdefault(tuple(map(int,f.coeffs())),[]).append(label)
        assert product==p;controls[key]={'origins':[label],'polynomial':list(key),'factors':factors}
    add('graph_denominator',B)
    for i,q in enumerate(G):
        for j,c in enumerate(q.values()):add('first37_'+str(i)+'_coefficient_'+str(j),up(c.den))
    for i,q in enumerate(basis['quartic_source_clears']):
        add('quartic_row_content_'+str(i),fmpz_poly(q['content']));add('quartic_row_denominator_'+str(i),fmpz_poly(q['denominator']))
    add('actual_positive_quartic_rref_denominator',fmpz_poly(basis['quartic_rref_denominator']))
    for i,q in enumerate(literal['completed_relations']):
        for j,(h,shift,c)in enumerate(q['lower_generator_coefficients']):
            v=text(c['n'])/text(c['d'])if isinstance(c,dict)else text(c[0])/text(c[1]);add('actual_lower_weight_'+str(i)+'_'+str(j),up(v.den))
    for i,q in enumerate(basis['positive_quartic_residuals']):
        for j,(h,shift,c)in enumerate(q['positive_reduction_trace']):add('actual_positive_reduction_'+str(i)+'_'+str(j),up(RF.decode(c).den))
    for r in archive('certificates/first_I_L21_second_kernel_positive_cubic.json.gz')['polynomial_controls']:add('second_kernel_'+r['role'],fmpz_poly(r['polynomial']))
    for s in archive('certificates/first_I_Q3_reduced_open_rank.json.gz')['four_extra_factors']:add('global_Q3_rank_gate_'+s,up(text(s).num))
    old=archive('certificates/first_I_global_AS_coefficient_support.json.gz')
    for r in old['squarefree_AS_necessary_support']:
        p=up(text(r['polynomial']).num)
        if not p:assert r['polynomial']=='k^2 + k*tau - 6*k + 1'and r['origins']==['root1_Q10'];continue
        add('complete_original_post_support_'+r['polynomial'],p)
    return A,B,text,G,basis,Stexts,controls,candidates


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_L21_closed_control_screen';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped L21 control screen'
    def expired(a,b):raise TimeoutError('600-second L21 finite control screen')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    A,B,text,G,basis,Stexts,controls,candidates=control_inventory()
    spec,data=sources(scratch/'raw');_,gates,U=inputs(scratch);geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');records=[]
    print('L21_COMPLETE_CONTROL_FIELDS',len(candidates),'totaldegree',sum(len(k)-1 for k in candidates),flush=True)
    for index,coeffs in enumerate(sorted(candidates,key=lambda c:(len(c),c))):
        g=fmpz_poly(list(coeffs));found=None;failed=[];attempts=0
        for prime in primerange(1009,3000):
            if not int(g.leading_coefficient())%prime:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
            for k in roots:
                if not int(B(k))%prime:continue
                tau=int(A(k))*pow(int(B(k)),-1,prime)%prime;pt=Point(k,tau,prime)
                if not all(pt.scalar(s)for s in Stexts):continue
                M=matrix_at(data,k,tau,prime,708);rank=M.rank();assert rank<=466;attempts+=1
                if rank==466:
                    try:cubic=cubic_witness(pt,geom)
                    except AssertionError as e:cubic={'status':'DEGENERATE_PENCIL_REQUIRES_ANOTHER_FRAME','error':str(e)}
                    found={'prime':int(prime),'k':k,'tau':tau,'source466_minor':minor_record(M,prime),'intrinsic_cubic':cubic,
                        'zero_critical_pencil_gates_exact':[i for i,s in enumerate(gates[3:],3)if not up(text(s).num)%g]};break
                failed.append({'prime':int(prime),'k':k,'tau':tau,'source708_rank':rank})
                if attempts>=6:break
            if found or attempts>=6:break
        records.append({'field_polynomial':list(coeffs),'degree':g.degree(),'origins':candidates[coeffs],'witness':found,'failed_rank_samples':failed})
        print('L21_FINITE_CONTROL_FIELD',index,'degree',g.degree(),'source466',bool(found),'kernel',found['intrinsic_cubic']['status']if found else'RANK_DROP','seconds',time.monotonic()-start,flush=True)
    pins=['research_inputs/first_I_graph_positive_quartic_L21.json.gz','certificates/first_I_graph_quartic_upper_bound_L21.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_tau24_all_closed_exclusion.json.gz','certificates/first_I_L2_all_closed_exclusion.json.gz','certificates/first_I_L21_second_kernel_positive_cubic.json.gz']
    report={'status':'DISCOVERY_ONLY_L21_ALL_POSITIVE_AND_POST_CONTROLS_SCREEN','controls':list(controls.values()),'records':records,
        'field_count':len(records),'coefficient_pair_count':sum(r['degree']for r in records),'fresh_original_source_sha256':spec['fresh_source_sha256'],
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start,
        'limits':['Closed A0 and post-ratio exclusions still require a fresh verifier and proof integration.','No zero finite residue is used for a characteristic-zero upper bound.']}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
