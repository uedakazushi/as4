#!/usr/bin/env python3
"""All-closed h=i quartic coefficient cover and geometric-generic AS proof.

600s/2GiB whole;generic two-variable Groebner stage120s,degree8,
parameterdegree100.Positive source memberships and every S pair checked.
Closed AS is asserted only atT3;no uniform Koszul open is inferred.
"""
import argparse,functools,hashlib,itertools,json,resource,signal,tempfile,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_hi_projective_conics import compute as conic_compute
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_simple_xy_one_source import source_data
from verify_first_I_simple_tau3_arithmetic_AS import compute as tau3_AS_compute
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_quartic_cover_and_generic_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def nested(fn,*args):
        assert time.monotonic()-start<480
        r=fn(*args);signal.alarm(max(1,int(600-(time.monotonic()-start))));return r
    inp=nested(conic_compute);assert inp['status']=='HI_PROJECTIVE_CONICS_ALL_CLOSED_CUBIC_RANK6'
    T,S,U,V=sp.symbols('T s u v');B=GaussianMultivariateFunctionField(T);ii=B(sp.I);tb=B(T);p,rs,ru=linear_frame(B)
    def encpoly(row):return sp.Poly(sum((sp.Rational(a)+sp.I*sp.Rational(b))*T**j for j,(a,b)in enumerate(row)),T,domain=sp.QQ_I)
    conics=[]
    for table in inp['conics_monomial_coefficient_tables']:
        conics.append(sum(encpoly(r['coefficient']).as_expr()*S**r['monomial'][0]*U**r['monomial'][1]*V**r['monomial'][2]for r in table))
    mons=[tuple(m)for m in inp['cubic_rows']];sources=[q*x for q in conics for x in[S,U,V]]
    M=sp.Matrix([[sp.Poly(q,S,U,V,domain=sp.QQ_I[T]).coeff_monomial(m)for q in sources]for m in mons])
    # Independent determinant expansion in native QQ polynomial pairs.
    Z=(fmpq_poly([]),fmpq_poly([]));O=(fmpq_poly([1]),fmpq_poly([]))
    def gauss(expr):
        poly=sp.Poly(expr,T,domain=sp.QQ_I);a=[];b=[]
        if poly.is_zero:return Z
        for j in range(max(int(poly.degree()),-1)+1):x,y=sp.expand(poly.nth(j)).as_real_imag();a.append(fmpq(str(x)));b.append(fmpq(str(y)))
        return fmpq_poly(a),fmpq_poly(b)
    add=lambda a,b:(a[0]+b[0],a[1]+b[1]);mul=lambda a,b:(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]);neg=lambda a:(-a[0],-a[1])
    def determinant(rows):
        n=len(rows);out=Z
        for pm in itertools.permutations(range(n)):
            term=O
            for j,k in enumerate(pm):
                if rows[j][k]==Z:term=Z;break
                term=mul(term,rows[j][k])
            if sum(pm[i]>pm[j]for i in range(n)for j in range(i+1,n))%2:term=neg(term)
            out=add(out,term)
        return out
    bezout=Z;records=[]
    for r in inp['selected_exact_minors']:
        rows=r['original_rows'];det=determinant([[gauss(M[i,j])for j in range(6)]for i in rows]);expected=gauss(encpoly(r['determinant_coefficients']).as_expr());assert det==expected
        weight=gauss(encpoly(r['Bezout_weight_coefficients']).as_expr());bezout=add(bezout,mul(weight,det));records.append((det,weight))
    G=gauss(encpoly(inp['exact_minor_gcd_coefficients']).as_expr());assert bezout==G==(fmpq_poly([0,0,0,0,-4,1]),fmpq_poly([]))
    bad=add(mul(records[0][1],add(records[0][0],O)),mul(records[1][1],records[1][0]));assert bad!=G
    K=sp.QQ_I.frac_field(T);qaff=[sp.expand(q.subs(V,1))for q in conics]
    signal.alarm(120);GB=sp.groebner(qaff,S,U,order='grevlex',domain=K);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    assert len(GB.polys)<=8 and all(g.total_degree()<=8 for g in GB.polys)
    for g in GB.polys:
        for coefficient in g.coeffs():
            n,d=sp.cancel(coefficient).as_numer_denom();assert sp.Poly(n,T,domain=sp.QQ_I).degree()<=100 and sp.Poly(d,T,domain=sp.QQ_I).degree()<=100
    selected=inp['selected_exact_minors'][0]['original_rows'];Minv=M.extract(selected,range(6)).inv(method='DM')
    def basis_proof(G,Q,MM,MI):
        positive=[]
        for g in G.polys:
            target={}
            for m,c in g.terms():assert sum(m)<=3;target[(m[0],m[1],3-sum(m))]=c
            vector=sp.Matrix([target.get(m,0)for m in mons]);weights=MI*vector.extract(selected,[0]);residual=MM*weights-vector
            assert all(sp.cancel(x)==0 for x in residual);positive.append([str(sp.cancel(x))for x in weights])
        assert all(G.reduce(q)[1]==0 for q in Q)
        for a,b in itertools.combinations(G.polys,2):
            ma=a.monoms(order=G.order)[0];mb=b.monoms(order=G.order)[0];lcma=a.coeff_monomial(ma);lcmb=b.coeff_monomial(mb);mm=tuple(max(x,y)for x,y in zip(ma,mb))
            pair=S**(mm[0]-ma[0])*U**(mm[1]-ma[1])*a.as_expr()/lcma-S**(mm[0]-mb[0])*U**(mm[1]-mb[1])*b.as_expr()/lcmb
            assert G.reduce(sp.expand(pair))[1]==0
        leads=[g.monoms(order=G.order)[0]for g in G.polys];ns=min(m[0]for m in leads if m[1]==0);nu=min(m[1]for m in leads if m[0]==0);assert ns<=8 and nu<=8
        standard=[(a,b)for a in range(ns)for b in range(nu)if not any(a>=x and b>=y for x,y in leads)];assert len(standard)==4
        return positive,standard
    positive,standard=basis_proof(GB,qaff,M,Minv)
    matrices=[tensor(B,p),tensor(B,[a+b for a,b in zip(p,rs)]),tensor(B,[a+b for a,b in zip(p,ru)])]
    C0,W0,R0=matrices[0];Cs,Ws,Rs=matrices[1];Cu,Wu,Ru=matrices[2]
    for WW in[W0,Ws,Wu]:
        for word in itertools.product(range(4),repeat=4):
            cyc=word[-1:]+word[:-1];assert WW[4*word[0]+word[1]][4*word[2]+word[3]]==ii*WW[4*cyc[0]+cyc[1]][4*cyc[2]+cyc[3]]
    Cexpr=[[B.to_sympy(a)+S*B.to_sympy(b-a)+U*B.to_sympy(c-a)for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(C0,Cs,Cu)]
    def pfaffians(expressions,domain):
        CP=[[sp.Poly(x,S,U,domain=domain)for x in row]for row in expressions];zero=sp.Poly(0,S,U,domain=domain)
        @functools.lru_cache(None)
        def pf(indices):
            if not indices:return sp.Poly(1,S,U,domain=domain)
            return sum(((-1 if j%2==0 else 1)*CP[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),zero)
        return pf
    pf=pfaffians(Cexpr,K);assert all(GB.reduce(pf(tuple(range(6))+(a,b)).as_expr())[1]==0 for a,b in itertools.combinations(range(6,12),2))
    Q3=[sp.expand(q.subs(T,3))for q in qaff];G3=sp.groebner(Q3,S,U,order='grevlex',domain=sp.QQ_I);M3=M.subs(T,3);pos3,std3=basis_proof(G3,Q3,M3,Minv.subs(T,3))
    pf3=pfaffians([[x.subs(T,3)for x in row]for row in Cexpr],sp.QQ_I);P3=pf3(tuple(range(6))).as_expr();assert all(G3.reduce(pf3(tuple(range(6))+(a,b)).as_expr())[1]==0 for a,b in itertools.combinations(range(6,12),2))
    def norm(expr):
        cols=[]
        for a,b in std3:
            rem=sp.Poly(G3.reduce(sp.expand(expr*S**a*U**b))[1],S,U,domain=sp.QQ_I);cols.append([rem.coeff_monomial(m)for m in std3])
        return sp.expand(sp.Matrix(cols).T.det())
    jac=sp.det(sp.Matrix([[sp.diff(q,x)for x in[S,U]]for q in Q3]));normP,normS,normJ=norm(P3),norm(S),norm(jac);assert normP!=0 and normS!=0 and normJ!=0
    top3=[sp.expand(B.to_sympy(a).subs(T,3)+S*B.to_sympy(b).subs(T,3)+U*B.to_sympy(c).subs(T,3))for a,b,c in zip(p,rs,ru)]
    assert all(sp.expand(-(a-b+2*c-2*d)-2*sp.I*e)==0 for a,b,c,d,e in[(top3[3],top3[4],top3[5],top3[6],top3[4])])
    with tempfile.TemporaryDirectory(prefix='hi_tau3_source_',dir=ROOT/'work')as tmp:
        from pathlib import Path
        sources,targets,spec=source_data(Path(tmp));rawmon=[tuple(w.count(j)for j in range(12))for w in itertools.combinations_with_replacement(range(12),4)]
        for a in range(15):
            expr=0
            for row,coefficient in sources[78*a].items():
                m=list(rawmon[row]);m[0]-=2;assert min(m)>=0 and sum(m)==2;term=sp.Integer(int(coefficient(3)))
                for z,e in zip(top3,m):
                    if e:term*=z**e
                expr+=term
            assert G3.reduce(sp.expand(expr))[1]==0
        assert G3.reduce(sp.Integer(1))[1]!=0
    closed=nested(tau3_AS_compute);assert closed==archive('certificates/first_I_simple_tau3_arithmetic_AS.json.gz')
    pins=['code/first_I_hi_projective_conics.py','code/first_I_hi_homogeneous_top_frame.py','code/first_I_h1_homogeneous_top_frame.py','code/first_I_simple_xy_one_source.py','certificates/first_I_simple_tau3_finite_candidates.json.gz','certificates/first_I_simple_tau3_arithmetic_AS.json.gz','research/proofs/FIRST_I_SIMPLE_TAU3_COMPLETE.tex','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex']
    report={'status':'HI_PROJECTIVE_QUARTIC_ALL_CLOSED_FINITE_FLAT_AND_ALL_GEOMETRIC_GENERIC_BRANCHES_KOSZUL_AS4',
        'all_closed_conic_cover_proof':inp,'both_actual_minors_independent_native_permutation_determinants':True,'exact_minor_Bezout_value':'T^4(T-4)','actual_minor_coefficient_change_rejected':True,
        'generic_affine_Groebner_basis':[str(g.as_expr())for g in GB.polys],'positive_original_cubic_memberships':positive,'all_generic_S_pairs_and_original_generators_zero':True,'generic_affine_standard_monomials':standard,
        'all_three_original_tensor_basis_cyclic_coefficients_exact':True,'all15_original_generic_border_Pfaffians_zero':True,
        'tau3_affine_Groebner_basis':[str(g.as_expr())for g in G3.polys],'tau3_positive_memberships':pos3,'tau3_standard_monomials':std3,
        'tau3_main_P_norm':str(normP),'tau3_s_norm':str(normS),'tau3_Jacobian_norm':str(normJ),
        'tau3_all_original15_Q_and_all_border_Pfaffians_zero':True,'tau3_all_four_distinct_points_Punit':True,'old_all_ten_tau3_actual_arithmetic_AS_replay_exact':True,
        'geometric_generic_AS_proof':'Every component of the finite flat proper degree4 conic cover meetsT3.All fourT3 points satisfy the original closed-candidate hypotheses and are Koszul AS by the retained exact theorem.On a normalization DVR,unit flattening minors and degreewise Nakayama/bar prove Koszul AS at every geometric generic branch.',
        'closed_parameter_geometry_scope':'AllT!=0,4:finite flat projective length4 conic cover;original top embedding onT!=0,2,4.',
        'pinned_inputs':{x:hashlib.sha256((ROOT/x).read_bytes()).hexdigest()for x in pins},
        'limits':['The AS claim here is geometric generic plus the verifiedT3 fiber;all other closed AS fibers are not proved uniformly.','No single Zariski Koszul open is inferred from infinitely many bar degrees.','All isomorphisms/Aut at special parameters,original-candidate exhaustiveness,and fullAS4 remain OPEN.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'hi quartic cover/generic AS replay mismatch'
