#!/usr/bin/env python3
"""Native positive h=i quartic cover/global Pf and geometric-generic AS.

600s/2GiB whole;all native bivariate degrees8,parameterdegree100,
100000terms/one million updates.No stopped SymPy evaluator is resumed.
"""
import argparse,functools,hashlib,itertools,json,resource,signal,tempfile,time
import sympy as sp
from pathlib import Path
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_projective_conics import compute as conic_compute
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_hi_native_quotient import Arithmetic,gaussian_poly,determinant,solve,encode_field,encode_polynomial,field_bounds
from first_I_simple_xy_one_source import source_data
from verify_first_I_simple_tau3_arithmetic_AS import compute as tau3_AS_compute
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_native_quartic_generic_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def nested(fn,*args):
        assert time.monotonic()-start<480
        result=fn(*args);signal.alarm(max(1,int(600-(time.monotonic()-start))));return result
    inp=nested(conic_compute);assert inp['status']=='HI_PROJECTIVE_CONICS_ALL_CLOSED_CUBIC_RANK6'
    T,S,U=sp.symbols('T s u');B=GaussianMultivariateFunctionField(T);ii=B(sp.I);one=B.one;zero=B.zero
    conics=[{tuple(r['monomial'][:2]):gaussian_poly(B,r['coefficient'])for r in table}for table in inp['conics_monomial_coefficient_tables']]
    qexpr=[sum(B.to_sympy(c)*S**m[0]*U**m[1]for m,c in q.items())for q in conics]
    signal.alarm(120);G=sp.groebner(qexpr,S,U,order='grevlex',domain=sp.QQ_I.frac_field(T));signal.alarm(max(1,int(600-(time.monotonic()-start))))
    def native_basis(G):return[{tuple(m):B(c)for m,c in p.terms()}for p in G.polys]
    A=Arithmetic(B,native_basis(G));assert len(A.basis)<=8;standard=A.standard_monomials()
    cols=[A.multiply(q,{mon:one})for q in conics for mon in[(1,0),(0,1),(0,0)]];mons=[tuple(m[:2])for m in inp['cubic_rows']];M=[[col.get(m,zero)for col in cols]for m in mons]
    bezout=zero;minor_records=[]
    for rec in inp['selected_exact_minors']:
        rows=rec['original_rows'];det=determinant(B,[M[j]for j in rows]);assert det==gaussian_poly(B,rec['determinant_coefficients']);weight=gaussian_poly(B,rec['Bezout_weight_coefficients']);bezout+=weight*det;minor_records.append([det,weight])
    assert bezout==B(T**4*(T-4));assert bezout+minor_records[0][1]!=bezout
    selected=inp['selected_exact_minors'][0]['original_rows']
    def prove_basis(api,qs,matrix):
        positive=[];linear=[]
        for g in api.basis:
            target=[g.get(m,zero)for m in mons];weights=solve(B,[matrix[j]for j in selected],[target[j]for j in selected]);assert all(sum((a*b for a,b in zip(row,weights)),zero)==value for row,value in zip(matrix,target))
            coeff=[{mon:weights[j]for j,mon in enumerate([(1,0),(0,1),(0,0)])if weights[j]},{mon:weights[j+3]for j,mon in enumerate([(1,0),(0,1),(0,0)])if weights[j+3]}]
            assert api.add(api.multiply(qs[0],coeff[0]),api.multiply(qs[1],coeff[1]))==g
            positive.append([encode_field(c)for c in weights]);linear.append(coeff)
        assert all(not api.normal_form(q)[0]for q in qs)
        for j,k in itertools.combinations(range(len(api.basis)),2):
            ma,mb=api.leads[j],api.leads[k];lcm=tuple(max(a,b)for a,b in zip(ma,mb));x={tuple(a-b for a,b in zip(lcm,ma)):one/api.basis[j][ma]};y={tuple(a-b for a,b in zip(lcm,mb)):one/api.basis[k][mb]}
            assert not api.normal_form(api.sub(api.multiply(x,api.basis[j]),api.multiply(y,api.basis[k])))[0]
        return positive,linear
    positive,linear=prove_basis(A,conics,M);print('NATIVE_HI_POSITIVE_GROEBNER_SOURCE_AND_ALL_S_PAIRS',time.monotonic()-start,flush=True)
    p,rs,ru=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,rs)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,ru)])
    for WW in[W0,Ws,Wu]:
        for word in itertools.product(range(4),repeat=4):
            cyc=word[-1:]+word[:-1];assert WW[4*word[0]+word[1]][4*word[2]+word[3]]==ii*WW[4*cyc[0]+cyc[1]][4*cyc[2]+cyc[3]]
    C=[[{m:c for m,c in[((0,0),a),((1,0),b-a),((0,1),c-a)]if c}for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(C0,Cs,Cu)]
    def pfaffian(api,CP):
        @functools.lru_cache(None)
        def pf(indices):
            if not indices:return api.constant(1)
            return api.sum(api.scale(api.multiply(CP[indices[0]][indices[j]],pf(indices[1:j]+indices[j+1:])),(-1 if j%2==0 else 1))for j in range(1,len(indices)))
        return pf
    pf=pfaffian(A,C);pf_records=[]
    for a,b in itertools.combinations(range(6,12),2):
        polynomial=pf(tuple(range(6))+(a,b));rem,weights=A.normal_form(polynomial);assert not rem
        direct=[A.sum(A.multiply(w,rows[j])for w,rows in zip(weights,linear))for j in range(2)]
        assert A.add(A.multiply(conics[0],direct[0]),A.multiply(conics[1],direct[1]))==polynomial
        pf_records.append({'extra_indices':[a,b],'positive_two_conic_weights':[encode_polynomial(q)for q in direct]})
    print('NATIVE_HI_ALL15_ORIGINAL_PF_POSITIVE_MEMBERSHIPS',time.monotonic()-start,flush=True)
    def special(c):
        def ev(poly):return sum((a*fmpq(3)**int(m[0])for m,a in poly.to_dict().items()),fmpq(0))
        den=ev(c.den);assert den
        return GaussianMultivariateFraction(B,B.context.constant(ev(c.real)/den),B.context.constant(ev(c.imag)/den),B.polynomial_one)
    conics3=[{m:special(c)for m,c in q.items()}for q in conics];Q3=[sum(B.to_sympy(c)*S**m[0]*U**m[1]for m,c in q.items())for q in conics3];G3=sp.groebner(Q3,S,U,order='grevlex',domain=sp.QQ_I);A3=Arithmetic(B,native_basis(G3));std3=A3.standard_monomials();M3=[[special(c)for c in row]for row in M];pos3,linear3=prove_basis(A3,conics3,M3)
    C3=[[{m:special(c)for m,c in q.items()}for q in row]for row in C];pf3=pfaffian(A3,C3)
    assert all(not A3.normal_form(pf3(tuple(range(6))+(a,b)))[0]for a,b in itertools.combinations(range(6,12),2))
    def norm(q):
        cols=[]
        for m in std3:
            rem=A3.normal_form(A3.multiply(q,{m:one}))[0];assert all(m in std3 for m in rem);cols.append([rem.get(m,zero)for m in std3])
        return determinant(B,list(map(list,zip(*cols))))
    jac=A3.sub(A3.multiply(A3.derivative(conics3[0],0),A3.derivative(conics3[1],1)),A3.multiply(A3.derivative(conics3[0],1),A3.derivative(conics3[1],0)))
    normP,normS,normJ=norm(pf3(tuple(range(6)))),norm({(1,0):one}),norm(jac);assert normP and normS and normJ
    tops=[{m:c for m,c in[((0,0),special(a)),((1,0),special(b)),((0,1),special(c))]if c}for a,b,c in zip(p,rs,ru)]
    hrec=A3.scale(A3.sub(A3.add(A3.sub(tops[3],tops[4]),A3.scale(tops[5],2)),A3.scale(tops[6],2)),-1);assert hrec==A3.scale(tops[4],2*ii)
    with tempfile.TemporaryDirectory(prefix='hi_native_source_',dir=ROOT/'work')as tmp:
        original,targets,spec=source_data(Path(tmp));rawmon=[tuple(w.count(j)for j in range(12))for w in itertools.combinations_with_replacement(range(12),4)]
        for j in range(15):
            value={}
            for row,poly in original[78*j].items():
                m=list(rawmon[row]);m[0]-=2;assert min(m)>=0 and sum(m)==2;term=A3.constant(int(poly(3)))
                for top,e in zip(tops,m):
                    if e:term=A3.multiply(term,A3.power(top,e))
                value=A3.add(value,term)
            assert not A3.normal_form(value)[0]
        assert A3.normal_form(A3.constant(1))[0]
    print('NATIVE_HI_TAU3_ALL_ORIGINAL_Q_PF_AND_THREE_UNIT_NORMS',time.monotonic()-start,flush=True)
    old=nested(tau3_AS_compute);assert old==archive('certificates/first_I_simple_tau3_arithmetic_AS.json.gz')
    def ep(c):return encode_field(c)
    pins=['code/first_I_hi_native_quotient.py','code/first_I_hi_projective_conics.py','code/first_I_hi_homogeneous_top_frame.py','code/first_I_h1_homogeneous_top_frame.py','code/first_I_simple_xy_one_source.py','certificates/first_I_simple_tau3_finite_candidates.json.gz','certificates/first_I_simple_tau3_arithmetic_AS.json.gz','research/proofs/FIRST_I_SIMPLE_TAU3_COMPLETE.tex']
    report={'status':'HI_NATIVE_ALL_CLOSED_PROJECTIVE_QUARTIC_COVER_AND_EVERY_GEOMETRIC_GENERIC_BRANCH_KOSZUL_AS4',
        'all_closed_conic_cover':inp,'both_minor_determinants_independent_native_permutation_expansions':True,'exact_minor_Bezout':'T^4(T-4)','actual_changed_minor_coefficient_rejected':True,
        'generic_native_Groebner_basis':[encode_polynomial(q)for q in A.basis],'all_original_positive_Groebner_memberships':positive,'all_source_and_S_pair_native_NF_identities_exact':True,'generic_standard_monomials':standard,
        'all15_original_generic_Pf_direct_positive_memberships':pf_records,'all768_original_basis_cyclic_coefficients_exact':True,
        'tau3_native_basis':[encode_polynomial(q)for q in A3.basis],'tau3_original_positive_memberships':pos3,'tau3_standard_monomials':std3,'tau3_main_P_norm':ep(normP),'tau3_s_norm':ep(normS),'tau3_Jacobian_norm':ep(normJ),
        'tau3_all_original15_Q_and_all_original_border_Pf_zero':True,'tau3_all_four_reduced_points_Punit':True,'old_all_ten_tau3_actual_AS_replay_exact':True,
        'geometric_generic_proof':'Proper finite flat degree4 conic cover has every component meetingT3.All fourT3 original candidates are reduced/Punit and Koszul AS by the replayed closed theorem.Normalization DVR,unit flattening minors and each internal-degree bar prove all geometric generic branches Koszul AS4.',
        'geometry_scope':'AllT!=0,4:finite flat projective coefficient cover of length4;original top embedding onT!=0,2,4.',
        'pinned_inputs':{x:hashlib.sha256((ROOT/x).read_bytes()).hexdigest()for x in pins},
        'limits':['The new AS assertion is geometric generic plusT3;uniform AS at other closed parameters is not proved.','No single Zariski Koszul open is inferred from all degreewise bar checks.','Otherh branches,original candidate exhaustiveness,special isomorphisms and fullAS4 remain OPEN.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'native hi cover/generic AS replay mismatch'
