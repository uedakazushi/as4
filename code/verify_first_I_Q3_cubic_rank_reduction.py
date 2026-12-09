#!/usr/bin/env python3
"""All original quadratic and50 positive cubic identities for rank=95+rank(M)."""
import argparse,hashlib,itertools,json,multiprocessing as mp,signal,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_uniform_cubic_rank import source,generate
from first_I_double_cubic_generic_exclusion import Division
from first_I_Q3_S_polynomial_input import build
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_Q3_cubic_rank_reduction.json.gz'
INPUT='research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz'
ENGINE=None
def decode(r):return VF(base.fmpq_mpoly(r['factor_free_rational_coefficient_core'],base.PC),r['signed_fixed_factor_valuations'],False)
def paircheck(col):
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('30-second independent cubic positive-identity replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(30);i,j=col['pair'];lc=tuple(max(a,b)for a,b in zip(ENGINE.LM[i],ENGINE.LM[j]));assert sum(lc)==3 and list(lc)==col['lcm'];z=VF();f={ENGINE.add(m,ENGINE.sub(lc,ENGINE.LM[i])):c for m,c in ENGINE.G[i].items()}
    for m,c in ENGINE.G[j].items():a=ENGINE.add(m,ENGINE.sub(lc,ENGINE.LM[j]));v=f.get(a,z)-c;f[a]=v
    cubic={};trace=[];seen=set()
    for h,shift,encoded in col['trace']:
        shift=tuple(shift);assert(h,shift)not in seen;seen.add((h,shift));assert h<37 and sum(shift)+sum(ENGINE.LM[h])==3;lead=ENGINE.add(ENGINE.LM[h],shift);assert ENGINE.key(lead)<ENGINE.key(lc),'not a strict standard representation';c=decode(encoded);trace.append((h,shift,c))
        if h>=15:assert shift==(0,)*9;cubic[h]=encoded
    for h in range(15,37):assert cubic.get(h,VF().encode())==col['cubic_coefficients'][h-15]
    # Multiplication of the saved positive identity,not rediscovery of
    # quotient coefficients. Descending order limits intermediate size.
    trace.sort(key=lambda r:ENGINE.key(ENGINE.add(ENGINE.LM[r[0]],r[1])),reverse=True)
    for h,shift,c in trace:
        for m,co in ENGINE.G[h].items():a=ENGINE.add(m,shift);v=f.get(a,z)-c*co;f[a]=v
    assert all(not c for c in f.values()),('cubic source identity failed',i,j)
    h,shift,c=trace[0];damaged={ENGINE.add(m,shift):-co for m,co in ENGINE.G[h].items()};assert any(damaged.values()),'changed trace coefficient accepted';assert time.monotonic()-start<30;signal.alarm(0)
    return {'pair':[i,j],'all_original_cubic_coefficients_exact':True,'strict_lower_lcm_source_trace':True,'actual_changed_trace_coefficient_rejected':True}
def compute():
    global ENGINE
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_cubic_rank_reduction_verify';scratch.mkdir(parents=True,exist_ok=True);inp=archive(INPUT);inventory=archive('research_inputs/first_I_A0_scalar_factors.json');assert inp['fixed_factor_polynomials']==[r['polynomial']for r in inventory['factors']];qs=source(scratch/'raw');qhash=hashlib.sha256(json.dumps([{str(m):c.encode()for m,c in q.items()}for q in qs]).encode()).hexdigest();q2=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz');assert q2['status']=='ORIGINAL_Q2_RANK15_ON_BOTH_REFLECTED_CURVES_AT_EVERY_S21_CLOSED_PARAMETER'and q2['fresh_original_quadrics_source_sha256']==qhash
    spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');path=spec['archive_sources'][4]['archive'];assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==inp['basis_source_sha256'];ENGINE=Division(archive(path));base.initialize(inventory['factors'],screen=True);ENGINE.G=[{m:VF.from_old(c)for m,c in g.items()}for g in ENGINE.G[:37]];quadheads=ENGINE.LM[:15];normal=[m for m in ENGINE.monomials[3]if not any(ENGINE.divides(lm,m)for lm in quadheads)];assert len(normal)==70 and len(set(ENGINE.LM[15:37]))==22
    assert len(set(quadheads))==15
    for i,g in enumerate(ENGINE.G):
        lc=g[ENGINE.LM[i]];assert lc.num==base.PC.constant(1)and not any(lc.valuations)
        if i>=15:assert all(m in normal for m in g)
    rawmodel=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());quadratic_checks=[]
    for qi,text in enumerate(rawmodel['quadrics']):
        f={m:VF.from_old(c)for m,c in ENGINE.parse(text).items()};z=VF();steps=0
        while f:
            options=[m for m in f if m in ENGINE.reducers];assert options,'original quadric not in regular monic quadratic span';m=max(options,key=ENGINE.key);h,shift=ENGINE.reducers[m];assert h<15;c=f.pop(m)
            for mon,co in ENGINE.G[h].items():
                if mon==ENGINE.LM[h]:continue
                a=ENGINE.add(mon,shift);v=f.get(a,z)-c*co
                if v:f[a]=v
                else:f.pop(a,None)
            steps+=1;assert steps<=1000
        quadratic_checks.append(qi)
    expected=[]
    for i in range(15):
        for j in range(i):
            if sum(max(a,b)for a,b in zip(ENGINE.LM[i],ENGINE.LM[j]))==3:expected.append([i,j])
    assert len(expected)==50 and [c['pair']for c in inp['columns']]==expected;results=[];pool=mp.get_context('fork').Pool(4)
    try:
        for r in pool.imap_unordered(paircheck,inp['columns'],chunksize=1):results.append(r);assert time.monotonic()-start<600
        pool.close();pool.join()
    except BaseException:pool.terminate();pool.join();raise
    M,scaling=build(inp);Mtext=[[str(p)for p in row]for row in M];fingerprint=hashlib.sha256(json.dumps(Mtext).encode()).hexdigest();controls=[];S21=generate(scratch/'units')['S21_factors']
    for kval,tval in[(4,3),(pow(27,-1,1009),981),(pow(64,-1,1009),473)]:
        p=Point(kval,tval)
        for s in S21+inp['fixed_factor_polynomials']:p.nonzero(s,'cubic_rank_formula_control_unit')
        small=nmod_mat([[int(c(p.k,p.tau))%p.p for c in row]for row in M],p.p).rank();mons=ENGINE.monomials[3];where={m:i for i,m in enumerate(mons)};C=nmod_mat(165,135,p.p)
        for j,q in enumerate(qs):
            for h in range(9):
                for m,c in q.items():shift=list(m);shift[h]+=1;den=int(c.den(p.k,p.tau))%p.p;assert den;C[where[tuple(shift)],9*j+h]=int(c.num(p.k,p.tau))%p.p*pow(den,-1,p.p)%p.p
        rank=C.rank();assert small==22 and rank==95+small;controls.append({'prime':p.p,'point':[p.k,p.tau],'original_cubic_rank':rank,'small_matrix_rank':small})
    assert len(results)==50 and time.monotonic()-start<600;pins=[INPUT,path,'research_inputs/first_I_A0_scalar_factors.json','certificates/first_I_Q2_reflected_uniform_rank.json.gz','code/first_I_factored_parameter_fraction.py','code/first_I_valuation_parameter_fraction.py'];report={'status':'EXACT_CLOSED_CUBIC_RANK_EQUALS95_PLUS_22_BY50_S_MATRIX_RANK_ON_KNOWN_OPEN','fresh_original_quadrics_source_sha256':qhash,'all15_original_quadratic_forward_identities_fresh':quadratic_checks,'all50_positive_cubic_standard_representations':sorted(results,key=lambda r:r['pair']),'quadratic_standard_cubic_count':70,'quadratic_triangular_subspace_dimension':95,'normal_monic_cubic_basis_count':22,'small_polynomial_matrix_dimensions':[22,50],'small_matrix_max_parameter_degree':max(max(map(int,p.degrees()))for row in M for p in row if p),'small_polynomial_matrix_sha256':fingerprint,'unit_row_column_scaling_recipe':scaling,'finite_rank_formula_controls':controls,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['On the two reflected curves,the proved all-closed Q2 rank15 and the15 fresh forward identities identify the original quadratic span with the15 regular monic quadrics whenever the19 pole factors are nonzero.','All50 degree3 quadratic S pairs have exact positive standard representations with every term strictly below its lcm. The22 cubic generators are monic,distinct-headed,and normal for the quadratic heads.','At each closed allowed point,row-echelonize the space spanned by the50 cubic coefficient columns. Its dimension r is rank(B);its leading monomials are r distinct quadratic-standard cubics.','The15 quadrics plus these r cubic combinations have the stated standard representations for every degree3 critical pair. Mixed critical pairs have degree at least4. The degree3 Buchberger criterion therefore gives original cubic rank95+r.','The explicit19-factor row/column scaling is invertible on the stated open,so rank(B)=rank(M) for the22x50 integer polynomial matrix. This is a structural equality for every closed point,not an inference from three finite checks.'],'limits':['Full rank22 of the small matrix is not proved;uniform cubic rank117 is still open.','Zero sets of the extra19 factors require their existing closed AS exclusion theorems before classification gluing. AS-excluded target count remains4735;full AS4 is incomplete.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'closed cubic rank-reduction replay mismatch'
