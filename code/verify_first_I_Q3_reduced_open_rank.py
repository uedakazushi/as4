#!/usr/bin/env python3
"""Cubic rank117 with only four extra factors beyond S21.

Fresh monic37/positive50 identities audit actual denominators and unit
scalings. The first determinant's additional L2 factor is handled by its
complete irreducible24 coefficient field, without inverting L2.
"""
import argparse, hashlib, json, signal, time
from flint import fmpz_poly, fmpz_mpoly, nmod_poly, nmod_mat
from sympy import primerange
from first_I_reflected_regular_points import ROOT, archive, Point
from first_I_uniform_cubic_rank import Units, generate
from first_I_Q3_S_polynomial_input import build
from first_I_cyclotomic_closed_point_lift import pivots
import verify_first_I_Q3_cubic_rank_reduction as reduction
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_Q3_reduced_open_rank.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second reduced-open cubic stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    fresh=reduction.compute()
    assert fresh==archive('certificates/first_I_Q3_cubic_rank_reduction.json.gz')
    scratch=ROOT/'work/first_I_Q3_reduced_open_rank_verify';scratch.mkdir(exist_ok=True)
    inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')
    T=inp['fixed_factor_polynomials'];extra=[T[i]for i in [0,3,8,9]]
    V=Units(generate(scratch/'S21')['S21_factors']+extra)
    negative=set();count=0
    for g in reduction.ENGINE.G:
        for c in g.values():
            count+=1
            for i,e in enumerate(c.valuations):
                if e<0:
                    assert V.test(fmpz_mpoly(T[i],PC))is not None
                    negative.add(i)
    trace_negative=set();trace_count=0
    for col in inp['columns']:
        for h,shift,encoded in col['trace']:
            trace_count+=1
            for i,e in enumerate(encoded['signed_fixed_factor_valuations']):
                if e<0:
                    assert V.test(fmpz_mpoly(T[i],PC))is not None
                    trace_negative.add(i)
    M,scaling=build(inp);scaling_support=set()
    for v in scaling['row_factor_shifts']+scaling['column_factor_shifts']:
        for i,e in enumerate(v):
            if e:
                assert V.test(fmpz_mpoly(T[i],PC))is not None
                scaling_support.add(i)
    # The two exact determinants remain the fixed integer identities. We
    # audit which factors can be inverted on the weaker open set.
    old=archive('certificates/first_I_Q3_reflected_uniform_rank.json.gz')['certificate']
    k,t=PC.gens();L=k*t-2*k-2
    remaining=[]
    for i,minor in enumerate(old['minors']):
        nonunits=[]
        for r in minor['known_unit_factors']:
            f=fmpz_mpoly(r['polynomial'],PC)
            if V.test(f)is None:nonunits.append((f,r['exponent']))
        assert nonunits==[(L,1)]if i==0 else nonunits==[]
        remaining.append([{'polynomial':str(f),'exponent':e}for f,e in nonunits])
    R=fmpz_mpoly(old['minors'][1]['residual'],PC)//int(old['minors'][1]['residual_integer_content'])
    resultant=L.resultant(R,'tau')
    rr=fmpz_poly([int(resultant.to_dict().get((i,0),0))for i in range(int(resultant.degrees()[0])+1)])
    content,ff=rr.factor();x=fmpz_poly([0,1]);Z=fmpz_poly([])
    major=[g for g,e in ff if g.degree()>1];assert len(major)==1
    g=major[0];assert g.degree()==24
    assert all(h in[x,x-1,x+1]for h,e in ff if h.degree()==1)
    A,B=2*x+2,x;assert g.gcd(B).degree()==0
    # Every original cleared equation is checked on every integer coefficient.
    original=[]
    for P in[L,R]:
        d=int(P.degrees()[1]);cc=[Z for j in range(d+1)]
        for(i,j),c in P.to_dict().items():cc[int(j)]+=int(c)*x**int(i)
        value=sum((cc[j]*A**j*B**(d-j)for j in range(d+1)),Z)
        assert not value%g;original.append(value.degree())
    found=None
    for p in primerange(1009,3000):
        if not int(g.leading_coefficient())%p:continue
        roots=sorted(-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in nmod_poly(g.coeffs(),p).factor()[1]if h.degree()==1)
        for kval in roots:
            if not kval:continue
            tau=int(A(kval))*pow(int(B(kval)),-1,p)%p;point=Point(kval,tau,p)
            if not all(point.scalar(str(f))for f in V.atoms):continue
            assert not point.scalar(str(L))and not point.scalar(str(R))
            mat=nmod_mat([[point.scalar(str(c))for c in row]for row in M],p);cols=pivots(mat)
            if len(cols)!=22:continue
            value=int(nmod_mat([[mat[i,j]for j in cols]for i in range(22)],p).det());assert value
            found={'prime':int(p),'k':kval,'tau':tau,'actual22_minor_columns':cols,
                   'actual22_minor_determinant':value};break
        if found:break
    assert found,'bounded24-field rank witness search failed'
    # The three old intersection fields were already proved with every T
    # factor nonzero, hence are valid on this weaker open as well.
    three=archive('certificates/first_I_Q3_global_uniform_rank.json.gz')
    assert [r['field_degree']for r in three['records']]==[28,56,58]
    pins=['certificates/first_I_Q2_global_uniform_rank.json.gz',
          'certificates/first_I_Q3_cubic_rank_reduction.json.gz',
          'certificates/first_I_Q3_reflected_uniform_rank.json.gz',
          'certificates/first_I_Q3_global_uniform_rank.json.gz',
          'research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz',
          'code/verify_first_I_Q3_cubic_rank_reduction.py','code/first_I_Q3_S_polynomial_input.py',
          'code/first_I_factored_parameter_fraction.py','code/first_I_valuation_parameter_fraction.py']
    report={'status':'ORIGINAL_CUBIC_RANK117_ON_S21_WITH_ONLY_T0_T3_T8_T9_NONZERO',
        'four_extra_factors':extra,'monic37_coefficient_count':count,
        'monic37_actual_denominator_factor_indices':sorted(negative),
        'all50_positive_identities_fresh':True,'positive_trace_coefficient_count':trace_count,
        'positive_trace_actual_denominator_factor_indices':sorted(trace_negative),
        'matrix_unit_scaling_factor_indices':sorted(scaling_support),
        'remaining_nonunit_factors_of_two_minors':remaining,
        'L2_field':{'resultant':list(map(int,rr.coeffs())),'resultant_integer_content':str(content),
                    'factors':[{'polynomial':list(map(int,h.coeffs())),'exponent':int(e)}for h,e in ff],
                    'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),
                    'tau_denominator':list(map(int,B.coeffs())),
                    'both_original_cleared_equation_degrees':original,'witness':found},
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
          'GlobalQ2rank15 identifies the original quadrics with the37-head basis whenever its actual denominators are units. Fresh monic37 coefficients,all50 positive S traces and all row/column scalings use only S21 and the four declared extra factors.',
          'The structural cubic rank formula therefore holds on this weaker open. The second exact determinant has only units times R;the first has only units times L2 and its three known residual components.',
          'Failure with a residual first component is already impossible by the complete fields28/56/58 and their actual22-minors. The only extra component L2 meets R in one24-field,plus S21 k0,+/-1.',
          'On L2,k is invertible and tau=2+2/k. Both original integer equations and the full resultant factorization exhaust this field. A good-prime actual22-minor is nonzero,hence nonzero in the irreducible24-field and every embedding.',
          'All closed parameters in S21 with T0*T3*T8*T9 nonzero consequently have original cubic rank117. No quartic scalar factor,Pf denominator curve or L2 is inverted.'],
        'limits':['The four listed factors may still be genuine cubic-coordinate gates;their zero sets remain separate.','OriginalA0 and AS exclusion on other gates,other charts and completeAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'24field minor',found['actual22_minor_determinant'],
          'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'reduced-open cubic certificate mismatch'
