"""Four finite P-zero orbit representatives, exact flattenings and A3 obstruction.

All arithmetic is characteristic zero. Wrapped regular representations are
used as finite free quotient algebras; no irreducibility or split-branch
assumption is needed because every pivot is certified a unit by its norm.
"""
from pathlib import Path
import time
from exact_gaussian_number_field import Field,Wrapped,tt,ii
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,leafpoly
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs

def verify_finite_Pzero_boundary(root):
    st=time.monotonic();src=construct_third_model(root);C,P=compact_recovery(src)
    E,F,W=src['E'],src['F'],src['W'];_,graphs=separate_graphs(P,E.square)
    reports=[]
    def run(name,pol,rg,ug,zg,expected,eta_zero):
        assert pol.gcd(pol.derivative()).degree()==0
        base=Wrapped(Field([(str(co),'0')for co in pol.coeffs()]));nt=base(tt);im=base(ii)
        def vp(p,at):
            out=base.zero
            for co in reversed(p.coeffs()):out=out*at+base(co)
            return out
        rr,at,zz=vp(rg,nt),vp(ug,nt),vp(zg,nt);assert rr*rr==base(2)
        dd=3-2*rr;bb=dd**3;t=rr/(2*dd**2)
        assert full_norm(t*(1-bb/at**2));YY=zz/(t*(1-bb/at**2));cache={}
        def leaf(v):
            key=(str(v.real),str(v.imag),str(v.den))
            if key not in cache:
                den=vp(leafpoly(v.den),at);assert full_norm(den)
                cache[key]=(vp(leafpoly(v.real),at)+im*vp(leafpoly(v.imag),at))/den
            return cache[key]
        def kv(v):return leaf(v.a)+rr*leaf(v.b)
        def ev(v):return kv(v.a)+YY*kv(v.b)
        assert YY*YY==kv(E.square);sq=ev(F.square);assert bool(sq)==(not eta_zero)
        if sq:
            assert full_norm(sq);J=IteratedQuadraticAlgebra(base,sq);eta=J.generator
        else:J=base;eta=J.zero
        def fv(v):return J(ev(v.a))+eta*J(ev(v.b))
        ww=[fv(v)for v in W];assert not fv(P)
        def echelon(rows):
            aa=[list(row)for row in rows];nr,nc=len(aa),len(aa[0]);rank=0;piv=[]
            for j in range(nc):
                idx=next((i for i in range(rank,nr)if full_norm(aa[i][j])),None)
                if idx is None:
                    assert all(not aa[i][j]for i in range(rank,nr)),('NONUNIT_REMAINDER',name,rank,j)
                    continue
                aa[rank],aa[idx]=aa[idx],aa[rank];iv=J.one/aa[rank][j]
                assert aa[rank][j]*iv==J.one
                aa[rank]=[v*iv for v in aa[rank]]
                for i in range(nr):
                    if i!=rank and aa[i][j]:
                        v=aa[i][j];aa[i]=[x-v*y for x,y in zip(aa[i],aa[rank])]
                piv.append(j);rank+=1
                if rank==nr:break
            assert all(not v for row in aa[rank:]for v in row)
            return aa[:rank],piv
        ranks=[];pivots=[]
        for d in [1,2,3,4]:
            rows=[[ww[i*4**(4-d)+j]for j in range(4**(4-d))]for i in range(4**d)]
            red,piv=echelon(rows);ranks.append(len(piv));pivots.append(piv)
        assert ranks==expected,(name,ranks)
        record={'name':name,'constant_quotient_modulus':str(pol),'r_graph':str(rg),'u_graph':str(ug),'Z_graph':str(zg),
            'eta_zero':eta_zero,'all256_original_top_coefficients_regular_and_evaluated':True,
            'exact_flattening_ranks':ranks,'pivot_columns':pivots,'all_pivots_full_QQ_norm_units_and_all_remainder_rows_zero':True}
        if name=='X17_Zminus34r':
            # Six independent columns of the FULL middle flattening. The old first-six
            # compact columns have rank five here and do not define the relations.
            cols=pivots[1];assert len(cols)==6
            R=[[ww[16*i+j]for j in cols]for i in range(16)]
            sym=[[R[4*i+j][q]+R[4*j+i][q]if i!=j else R[4*i+i][q]for q in range(6)]for i in range(4)for j in range(i,4)]
            sr,sp=echelon(sym);assert len(sp)==5
            M=[]
            for a in range(4):
                for b in range(4):
                    for c in range(4):
                        M.append([R[4*a+b][j]if z==c else J.zero for z in range(4)for j in range(6)]+
                            [R[4*b+c][j]if z==a else J.zero for z in range(4)for j in range(6)])
            red,piv=echelon(M);assert len(piv)==42 and 64-len(piv)==22
            record.update(actual_relation_columns=cols,actual_symmetric_projection_dimension=5,
                degree3_relation_matrix_shape=[64,48],degree3_exact_rank=42,degree3_quotient_dimension=22,degree3_pivot_columns=piv)
        reports.append(record)
        print('PASS_EXACT_FINITE_PZERO_REPRESENTATIVE',name,ranks,record.get('degree3_quotient_dimension'),time.monotonic()-st,flush=True)
    p2=qqpoly('u^2-2');rg=qqpoly('u');delta=qqpoly('3-2*u')
    run('X9_Zplus6r',p2,rg,delta,qqpoly('6*u'),[4,4,4,1],False)
    run('X9_Zminus6r',p2,rg,delta,qqpoly('-6*u'),[4,4,4,1],True)
    run('X1_Zminus2r',p2,rg,-delta,qqpoly('-2*u'),[3,4,3,1],False)
    b4=qqpoly('u^4-120*u^3+270*u^2-120*u+1');r4=qqpoly(graphs['u^4-120*u^3+270*u^2-120*u+1']['critical_r_graph'])
    run('X17_Zminus34r',b4,r4,qqpoly('u'),-34*r4,[4,6,4,1],False)
    return {'status':'PASS_THIRD_ALL_FINITE_PZERO_TOPS_EXCLUDED',
        'representatives':reports,'all_four_finite_Pzero_orbit_representatives_excluded':True,
        'first_three_fail_required_top_rank_4_6_4_1':True,
        'fourth_uses_actual_full_contraction_relation_space_and_A3_22_not_20':True,
        'all_finite_nonzero_third_primitive_top_candidates_AS_iff_Punit_uses_written_parent_group_extension_and_cover':True,
        'u0_infinity_other_components_and_full_AS4':False,'seconds':time.monotonic()-st}
