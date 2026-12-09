"""Fresh closed actual r^2+1 parent rows, six minors, and a scalar AS unit.

No solver or finite-field observation is used in this fixed replay.
"""
import itertools,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_r_squared_plus_one_arithmetic import make_closed
from first_I_diagonal_qplus_closed_H_formal_parent_minor_source import selected_original_cover_quadratics,selected_J_even_odd_descent,invariant_arithmetic
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_r_squared_plus_one_five_parent_rows_six_scalar_n_minus_one_squared_QQ_weights.json.gz'

def extra_original_six(previous):
    chart=previous['fresh_genuine_actual_J_mR_Cayley_parent_chart_two_way_graphs'];basis=previous['fresh_original_H_zero_actual_J_invariant_affine_phase_basis_and_all_two_way_coefficients'];base=previous['fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps']
    q6=selected_original_cover_quadratics(chart,[6]);d6=selected_J_even_odd_descent(chart,basis,q6)
    st=time.monotonic();signal.alarm(120);c=invariant_arithmetic(chart);a=c.a;mons=list(map(tuple,base['actual_true_phase_monomials_T_W_B']));U=[a.bound(fmpq_mpoly(t,a.C))for t in base['actual_literal_known_parent_unit_column_scales']];rows=[];scales=[]
    for rec in d6['actual_all_selected_original_positive_even_odd_quadratics']:
        assert rec['actual_original_owner']==6
        for name in ['actual_even_T_W_B_quadratic','actual_odd_divided_rho_T_W_B_quadratic']:
            dd={tuple(mo):a.poly(a.bound(fmpq_mpoly(t,a.C)))for mo,t in rec[name]};R,W=c.normalize([dd.get(mo,a.Z)for mo in mons],[a.O]);scales.append(a.encode(W[0]))
            for j,F in enumerate(R):
                Q,rem=divmod(F[0],U[j]);assert not rem;a.bound(Q);assert a.pmul(Q,U[j])==F[0];R[j]=a.poly(Q)
            rows.append(list(map(a.encode,R)))
    assert len(rows)==2
    return finish(a,st,{'actual_fresh_original6_cover_source':q6,'actual_fresh_original6_J_parity_descent':d6,'actual_normalized_two_original6_parity_rows':rows,'actual_known_parent_unit_normalization_scales':scales})

def closed_positive_five_rows(previous,extra,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();old=arithmetic(('m','x','y','w','k'));base=previous['fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps'];M=[[old.decode(F)for F in row]for row in base['actual_formal_three_by_three_parent_matrix']];xg=a.norm(r*(s-1),s+1)
    assert not c.sub(a.norm(r-1,r+1),a.poly(r))[0];assert not c.sub(c.sub(c.sub(a.poly(n),a.O),c.add(a.poly(r),a.norm(a.o,r))),a.poly(n-1))[0]
    cache={}
    def sub(P):
        key=str(P)
        if key in cache:return cache[key]
        dd={}
        for mo,v in P.to_dict().items():
            em,ex,ey,ew,ek=map(int,mo);assert ew==0;loc=(em,ex,0,0,ek);dd[loc]=dd.get(loc,0)+v*(-1)**ey
        PP=old.bound(old.C.from_dict(dd));out=a.Z
        for j in range(max(0,int(PP.degrees()[1])),-1,-1):
            Q=coefficient(old,PP,1,j);mapped=a.z
            for mo,v in Q.to_dict().items():
                em,ex,ey,ew,ek=map(int,mo);assert ex==ey==ew==0;mapped=a.bound(mapped+v*(n-1)**em*k**ek)
            out=c.add(c.mul(out,xg),a.poly(mapped))
        cache[key]=out;return out
    def subF(F):
        N,D=F;NN,DD=sub(N),sub(D);assert c.unit(DD[0]);return c.mul(NN,c.inv(DD))
    baseinds=list(range(10))+[14,15];table={i:list(map(old.decode,row))for i,row in zip(baseinds,base['actual_selected_twelve_quadratic_source'])};ee=[[old.decode(F)for F in row]for row in extra['actual_normalized_two_original6_parity_rows']];table.update({12:ee[0],13:ee[1]});inds=sorted(table);assert inds==fixed['actual_general_source_parity_indices'];O=[[subF(F)for F in table[i]]for i in inds];W=[[subF(old.decode(F))for F in row]for row in fixed['actual_general_two_positive_row_weights']];T=[[subF(old.decode(F))for F in row]for row in fixed['actual_general_two_positive_row_targets']];assert len(W)==len(T)==2 and all(len(row)==14 for row in W)and all(len(row)==9 for row in T)
    inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in O+W+T for F in row);refs=0
    for ww,target in zip(W,T):
        for j,F in enumerate(target):
            S=a.Z
            for wi,row in zip(ww,O):
                if not wi[0]or not row[j][0]:continue
                V=a.mul(wi,row[j]);refs+=len(V[0].to_dict())+len(V[1].to_dict());assert refs+inp<=100000;S=c.add(S,c.norm(V))
            assert not c.sub(S,F)[0]
        assert all(not F[0]for j,F in enumerate(target)if j not in[1,2,6])
    A=[[subF(F)for F in row]for row in M]+[[row[j]for j in[1,2,6]]for row in T]
    def normrow(row):
        R,Q=c.normalize(row,[a.O]);U=a.o
        for F in c.actual_parent_monic_factors:
            while any(V[0]for V in R):
                vals=[];yes=True
                for V in R:
                    NN,rem=divmod(V[0],F);a.bound(NN);a.bound(rem)
                    if c.red(rem):yes=False;break
                    NN=c.red(NN);assert not c.red(a.pmul(NN,F)-V[0]);vals.append(a.poly(NN))
                if not yes:break
                R=vals;U=a.pmul(U,F)
        a.unit(U);scale=c.mul(Q[0],c.inv(a.poly(U)));return R,scale
    R=[];rowunits=[]
    for row in A:
        rr,U=normrow(row);R.append(rr);rowunits.append(U)
    colunits=[]
    for j in range(3):
        U=a.o
        for F in c.actual_parent_monic_factors:
            while any(row[j][0]for row in R):
                vals=[];yes=True
                for row in R:
                    NN,rem=divmod(row[j][0],F);a.bound(NN);a.bound(rem)
                    if c.red(rem):yes=False;break
                    NN=c.red(NN);assert not c.red(a.pmul(NN,F)-row[j][0]);vals.append(a.poly(NN))
                if not yes:break
                U=a.pmul(U,F)
                for row,V in zip(R,vals):row[j]=V
        a.unit(U);colunits.append(U)
    for i,row in enumerate(R):R[i],U=normrow(row);rowunits[i]=c.mul(rowunits[i],U)
    assert all(F[1]==a.o for row in R for F in row)
    inp+=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in A+R for F in row)+sum(len(F[0].to_dict())+len(F[1].to_dict())for F in rowunits)+sum(len(F.to_dict())for F in colunits)
    assert refs+inp<=100000
    return finish(a,st,{'actual_closed_parent_graphs':'r²+1=0,rho=r,y=-1,m=n-1,x=r*(s-1)/(s+1),ell=-(s-r)*(s+1)/(s*r); original k unchanged', 'actual_closed_fourteen_quadratic_source':[[a.encode(F)for F in row]for row in O],'actual_closed_two_literal_positive_weights':[[a.encode(F)for F in row]for row in W],'actual_closed_two_necessary_phase_rows':[[a.encode(F)for F in row]for row in T],'actual_all18_positive_phase_backmaps_exact':True,'actual_parent_unit_row_scales':list(map(a.encode,rowunits)),'actual_parent_unit_column_scales':list(map(str,colunits)),'actual_original_three_plus_two_parent_rows':[[a.encode(F)for F in row]for row in A],'actual_primitive_five_by_three_parent_matrix':[[a.encode(F)for F in row]for row in R],'actual_numeric_field_monic_parent_unit_proofs':c.actual_working_unit_monic_factor_proofs,'actual_all_unreduced_reference_terms':refs,'actual_source_weights_targets_input_terms':inp})

def six_parent_minors(five):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;R=[[a.decode(F)for F in row]for row in five['actual_primitive_five_by_three_parent_matrix']];refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row);records=[]
    for rows in[(0,1,2),(0,1,3),(0,2,3),(1,2,3),(0,1,4),(0,2,4)]:
        D=a.Z
        for perm in itertools.permutations(range(3)):
            sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));V=a.poly(a.C.constant(sign))
            for i,j in enumerate(perm):
                raw=a.mul(V,R[rows[i]][j]);refs+=len(raw[0].to_dict())+len(raw[1].to_dict());assert refs+inp<=100000;V=c.norm(raw)
            D=c.add(D,V)
        assert D[1]==a.o;F=D[0];U=a.o
        for G in c.actual_parent_monic_factors:
            while F and any(mo[0]or mo[1]for mo in F.to_dict()):
                Q,rem=divmod(F,G);a.bound(Q);a.bound(rem)
                if c.red(rem):break
                Q=c.red(Q);assert not c.red(a.pmul(Q,G)-F);F=Q;U=a.pmul(U,G)
        a.unit(U);records.append({'actual_three_rows':rows,'actual_full_determinant':a.encode(D),'actual_removed_known_parent_AS_unit':str(U),'actual_primitive_parent_scalar_necessity':str(F)})
    assert refs+inp+sum(len(fmpq_mpoly(rec['actual_primitive_parent_scalar_necessity'],a.C).to_dict())for rec in records)<=100000
    return finish(a,st,{'actual_six_positive_scalar_minor_records':records,'actual_all_matrix_reference_terms':refs,'actual_matrix_input_terms':inp,'all_six_minors_necessary_at_every_original_AS_point':True})

def six_QQ_unit(scalars,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();P=[a.bound(fmpq_mpoly(rec['actual_primitive_parent_scalar_necessity'],a.C))for rec in scalars['actual_six_positive_scalar_minor_records']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_six_literal_QQ_unit_weights']];T=a.bound(fmpq_mpoly(fixed['actual_known_parent_AS_unit_target'],a.C));assert T==(n-1)**2 and c.unit(T)and len(P)==len(W)==6;refs=0;inp=sum(len(F.to_dict())for F in P+W+[T]);full=a.z
    for F,V in zip(P,W):
        raw=a.pmul(F,V);refs+=len(raw.to_dict());assert refs+inp<=100000;full=a.bound(full+raw)
    assert c.red(full)==T;f=k*k+2*k-1;g=r*r+1;Qf,R=divmod(full-T,f);Qg,rem=divmod(R,g);a.bound(Qf);a.bound(Qg);assert not rem;assert a.bound(T+a.pmul(f,Qf)+a.pmul(g,Qg))==full;assert refs+inp+len(Qf.to_dict())+len(Qg.to_dict())<=100000
    return finish(a,st,{'actual_six_scalar_sources':list(map(str,P)),'actual_six_literal_QQ_weights':list(map(str,W)),'actual_known_parent_AS_unit_target':str(T),'actual_full_unreduced_weighted_scalar_sum':str(full),'actual_full_original_k_minpoly_correction':str(Qf),'actual_full_original_r_minpoly_correction':str(Qg),'actual_all_unreduced_reference_terms':refs,'actual_all_source_weights_target_input_terms':inp,'all_closed_H_zero_r_squared_plus_one_original_AS_empty':True,'r_squared_plus_one_AS_unit_on_entire_original_closed_H_zero_AS_domain':True})
