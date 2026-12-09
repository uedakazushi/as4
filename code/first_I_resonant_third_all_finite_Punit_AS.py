"""Exact P-unit branch separation and a 47-condition finite Koszul core."""
from pathlib import Path
import json,time,functools,itertools
from flint import fmpq_poly,nmod_poly
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import encode
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,leafpoly,Ring,Elt,PRIME,modular,matrix_factory,determinant,selected_matrix

def separate_graphs(P,Ysquare):
    assert not P.b
    P0,P1=P.a.a,P.a.b;u=fmpq_poly([0,1]);cases=[];records={}
    def inverse(p,g):
        gg,s,t=p.xgcd(g);assert gg.degree()==0 and gg[0]
        return(s/gg[0])%g
    def leaf(v,g):
        assert not v.imag
        return(leafpoly(v.real)*inverse(leafpoly(v.den),g))%g
    def kval(v,r,g):return(leaf(v.a,g)+r*leaf(v.b,g))%g
    data=[('u^2-6*u+1',(3-u)/2),('u^2+6*u+1',(3+u)/2),('u^2-34*u+1',(17-u)/12),('u^2+34*u+1',(17+u)/12)]
    for j,(formula,rzero)in enumerate(data):
        g=qqpoly(formula);rzero%=g;assert not(rzero*rzero-2)%g;rz=-rzero
        a0,b0=kval(P0,rzero,g),kval(P1,rzero,g)
        a1,b1=kval(P0,rz,g),kval(P1,rz,g);n=(a1*a1-kval(Ysquare,rz,g)*b1*b1)%g
        assert n.gcd(g).degree()==0
        cases.append({'name':'quadratic_'+str(j)+'_complement','factor':formula,'r_graph':str(rz),'Y_graph':None})
        rec={'critical_r_graph':str(rzero),'complement_r_all_Y_Punit':True}
        if j in [0,2]:
            assert not a0 and not b0
            rec['critical_r_all_Y_Pzero']=True
        else:
            assert a0.gcd(g).degree()==0 and b0.gcd(g).degree()==0
            yy=(a0*inverse(b0,g))%g;assert not(yy*yy-kval(Ysquare,rzero,g))%g
            cases.append({'name':'quadratic_'+str(j)+'_critical_Yplus','factor':formula,'r_graph':str(rzero),'Y_graph':str(yy)})
            rec.update(critical_r_all_Y_Pzero=False,critical_Punit_Y_plus=str(yy),critical_Pzero_Y_minus=str(-yy))
        records[formula]=rec
    formula='u^4-120*u^3+270*u^2-120*u+1';g=qqpoly(formula)
    def pair(v):return(leaf(v.a,g),leaf(v.b,g))
    def add(a,b):return((a[0]+b[0])%g,(a[1]+b[1])%g)
    def neg(a):return(-a[0],-a[1])
    def mul(a,b):return((a[0]*b[0]+2*a[1]*b[1])%g,(a[0]*b[1]+a[1]*b[0])%g)
    a,b,sq=pair(P0),pair(P1),pair(Ysquare)
    n=add(mul(a,a),neg(mul(sq,mul(b,b))))
    rzero=(-n[0]*inverse(n[1],g))%g;assert not(rzero*rzero-2)%g
    a0,b0=kval(P0,rzero,g),kval(P1,rzero,g)
    assert a0.gcd(g).degree()==0 and b0.gcd(g).degree()==0
    yy=(a0*inverse(b0,g))%g;assert not(yy*yy-kval(Ysquare,rzero,g))%g
    rz=-rzero;a1,b1=kval(P0,rz,g),kval(P1,rz,g)
    assert((a1*a1-kval(Ysquare,rz,g)*b1*b1)%g).gcd(g).degree()==0
    cases += [{'name':'quartic_complement','factor':formula,'r_graph':str(rz),'Y_graph':None},{'name':'quartic_critical_Yplus','factor':formula,'r_graph':str(rzero),'Y_graph':str(yy)}]
    records[formula]={'critical_r_graph':str(rzero),'complement_r_all_Y_Punit':True,'critical_Punit_Y_plus':str(yy),'critical_Pzero_Y_minus':str(-yy)}
    assert len(cases)==8
    return cases,records

def core_conditions(norms,ref):
    omitted={label for label in norms if label.startswith('distinct_points_')and all(int(j)>=2 for j in label.split('_')[-2:])}
    assert len(omitted)==6
    needed={label:row for label,row in norms.items()if label not in omitted};assert len(needed)==47
    tested={tuple(map(int,k.split('_')[-2:]))for k in needed if k.startswith('distinct_points_')}
    assert len(tested)==9
    pred={0:0,1:1,2:5,3:2,4:3,5:4}
    for ids in ref['ideal_point_subsets'].values():
        if len(ids)>=2:assert any(tuple(sorted((pred[a],pred[b])))in tested for a,b in itertools.combinations(ids,2))
    hilbert={0:[0]*6}
    for label,ids in ref['ideal_point_subsets'].items():
        n=len(ids)
        if n:hilbert[int(label)]=[0,n,3 if n==1 else 5 if n==2 else 6,3 if n==1 else 4,1,0]
    for label,(old,point,colon)in ref['filtration'].items():
        assert len(ref['ideal_point_subsets'][label])==len(ref['ideal_point_subsets'][str(old)])+1
        assert [[1,4,6,4,1][d]-hilbert[int(label)][d+1]+hilbert[old][d+1]for d in range(5)]==hilbert[colon][:5]
    return needed,omitted

def verify_all_finite_Punit(root,parent,degree40,literals):
    st=time.monotonic();src=construct_third_model(root);C,P=compact_recovery(src)
    cases,graphs=separate_graphs(P,src['E'].square)
    ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text())
    needed,omitted=core_conditions(degree40['selected_norms'],ref)
    assert literals['prime']==PRIME and set(literals['cases'])=={c['name']for c in cases}
    assert set(literals['omitted_redundant_cycle_pair_minors'])==omitted
    R,W=src['R'],src['W'];count=0;compressed=0;degrees={}
    print('PASS_FRESH_P0_P1_AND_COMPLETE_EIGHT_PUNIT_GRAPH_SEPARATION',time.monotonic()-st,flush=True)
    for case in cases:
        name=case['name'];data=literals['cases'][name];g=qqpoly(case['factor']);mod=modular(g)
        assert mod.degree()==g.degree()and qqpoly(data['factor'])==g
        assert not(qqpoly(data['r_graph'])-qqpoly(case['r_graph']))%g
        if case['Y_graph']is None:assert data['Y_graph']is None
        else:assert not(qqpoly(data['Y_graph'])-qqpoly(case['Y_graph']))%g
        A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1)
        @functools.cache
        def lp(s):return Elt(A,modular(qqpoly(s)))
        rr=Ai(lp(case['r_graph']));assert rr*rr==Ai(2)
        def dl(v):return(Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
        def dk(v):return dl(v[0])+rr*dl(v[1])
        if case['Y_graph']is None:
            E=IteratedQuadraticAlgebra(Ai,dk(parent['s_square']))
            def de(v):return NativeQuadraticFraction(E,dk(v[0]),dk(v[1]))
            degrees[name]=16
        else:
            E=Ai;YY=Ai(lp(case['Y_graph']));assert YY*YY==dk(parent['s_square'])
            def de(v):return dk(v[0])+YY*dk(v[1])
            degrees[name]=8
        F=IteratedQuadraticAlgebra(E,de(parent['f_square']))
        def df(v):return NativeQuadraticFraction(F,de(v[0]),de(v[1]))
        Q=IteratedQuadraticAlgebra(F,df(parent['aux_square']))
        def dq(v):return NativeQuadraticFraction(Q,df(v[0]),df(v[1]))
        def norm(v):
            while isinstance(v,NativeQuadraticFraction):v=v.norm()
            return v.v
        rowsR=[[Q(df(encode(v)))for v in row]for row in R];valuesW=[Q(df(encode(v)))for v in W];ii=Q(Ai.generator)
        points=[[Q.zero,Q.one,ii,Q.zero],[Q.zero,Q.one,-ii,Q.zero]]+[[dq(v)for v in row]for row in parent['four_cycle_points']]
        mf=matrix_factory(rowsR,valuesW,points,Q,ref)
        assert set(data['ranks'])==set(needed)
        for label,w in data['ranks'].items():
            assert w['original_selected_minor']==needed[label]['minor']
            rows=mf(label);rank=len(needed[label]['minor']['rows'])if'rows'in needed[label]['minor']else 1
            assert w['rank']==rank
            if 'left_integer_compression'in w:
                L,Cc=w['left_integer_compression'],w['right_integer_compression'];nr,nc=len(rows),len(rows[0])
                assert len(L)==rank and all(len(row)==nr for row in L)
                assert len(Cc)==nc and all(len(row)==rank for row in Cc)
                assert all(isinstance(v,int)for row in L+Cc for v in row)
                tmp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Q.zero)for j in range(nc)]for row in L]
                matrix=[[sum((tmp[i][j]*Cc[j][k]for j in range(nc)if Cc[j][k]),Q.zero)for k in range(rank)]for i in range(rank)];compressed+=1
            else:matrix=selected_matrix(rows,needed[label]['minor'])
            n=norm(determinant(matrix,Q.zero));assert n==nmod_poly(w['norm'],PRIME)
            s=nmod_poly(w['bezout_norm'],PRIME);t=nmod_poly(w['bezout_modulus'],PRIME)
            assert s*n+t*mod==nmod_poly([1],PRIME);count+=1
        print('PASS_ALL47_CORE_RANK_NORMS',name,time.monotonic()-st,flush=True)
    assert count==376
    return {'status':'PASS_THIRD_ALL_FINITE_NONZERO_PUNIT_KOSZUL_AS_BRANCHES',
        'exact_raw_compact_P_independent_eta':True,'complete_Punit_and_Pzero_boundary_graphs':graphs,
        'Punit_graph_count':8,'core_rank_conditions':47,'omitted_cycle_only_pair_distinctions':sorted(omitted),
        'all_reference_ideal_inverse_sigma_annihilator_pairs_covered_by_remaining9':True,
        'all11_colon_dimension_vectors_match_without_cycle_point_distinctness':True,
        'full_graph_conjugate_degrees':degrees,'positive_unit_rank_Bezout_witnesses':376,'compressed_minor_count':compressed,
        'finite_free_monic_algebras_allowed_without_radical_unit_assumption':True,
        'monic_norm_counts_ramified_conjugates_with_multiplicity':True,
        'all_closed_nonzero_u_Punit_members_Koszul_AS_uses_parent_D13_and_written47_core_lemma':True,
        'Pzero_member_AS_classification_u0_infinity_full_third_isomorphism_candidate_exhaustion_full_AS4':False,
        'seconds':time.monotonic()-st}
