"""A further global formal minor and whole x=3,y=5 parent fibre exclusion."""
import itertools,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_closed_H_formal_parent_minor_source import invariant_arithmetic
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_additional_fourth_parent_row_and_x_three_y_five_all_m_AS_exclusion_literal_weights.json.gz'

def additional_parent_row(previous,fixed):
    st=time.monotonic();signal.alarm(120);chart=previous['fresh_genuine_actual_J_mR_Cayley_parent_chart_two_way_graphs'];base=previous['fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps'];c=invariant_arithmetic(chart);a=c.a;O=[[a.decode(t)for t in row]for row in base['actual_selected_twelve_quadratic_source']];W=list(map(a.decode,fixed['actual_literal_positive_weights']));T=list(map(a.decode,fixed['actual_necessary_phase_row']));assert len(W)==12 and len(T)==9;assert all(not F[0]for j,F in enumerate(T)if j not in[1,2,6]);inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in O+[W,T]for F in row);refs=0
    for wi in W:a.unit(wi[1])
    for j,F in enumerate(T):
        S=a.Z
        for wi,row in zip(W,O):
            if not wi[0]or not row[j][0]:continue
            V=a.mul(wi,row[j]);refs+=len(V[0].to_dict())+len(V[1].to_dict());assert refs+inp<=100000;S=c.add(S,c.norm(V))
        assert not c.sub(S,F)[0]
    A=base['actual_formal_three_by_three_parent_matrix']+[[a.encode(T[j])for j in[1,2,6]]]
    return finish(a,st,{'actual_original_twelve_quadratic_source':[[a.encode(F)for F in row]for row in O],'actual_literal_positive_weights':list(map(a.encode,W)),'actual_additional_necessary_phase_row':list(map(a.encode,T)),'actual_four_by_three_parent_matrix':A,'actual_all9_full_k2_positive_backmaps_exact':True,'actual_reference_terms':refs,'actual_source_weights_targets_input_terms':inp})

def exact_entire_m_fibre(previous,positive,fixed):
    st=time.monotonic();signal.alarm(120);chart=previous['fresh_genuine_actual_J_mR_Cayley_parent_chart_two_way_graphs'];c=invariant_arithmetic(chart);a=c.a;m,x,y,w,k=a.C.gens();assert fixed['actual_specialized_parent_x_y']==[3,5];A=[[a.decode(F)for F in row]for row in positive['actual_four_by_three_parent_matrix']]
    def at(P):
        V=a.z
        for mo,q in P.to_dict().items():
            em,ex,ey,ew,ek=map(int,mo);assert ew==0;V=a.bound(V+q*3**ex*5**ey*m**em*k**ek)
        return V
    E=[[a.norm(at(N),at(D))for N,D in row]for row in A];assert all(F[1]==a.o for row in E for F in row);gates=[]
    for F in a.units:
        if any(mo[3]for mo in F.to_dict()):continue
        G=at(F);assert G and int(G.degrees()[0])<=1;gates.append(G)
    gates.append(a.C.constant(6));records=[];refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in E for F in row)+sum(len(F.to_dict())for F in gates)
    def prod(F,H):
        nonlocal refs
        V=a.pmul(F,H);refs+=len(V.to_dict());assert refs+inp<=100000;return V
    def mul(F,H):return c.norm((prod(F[0],H[0]),prod(F[1],H[1])))
    for rows in[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        D=a.Z
        for perm in itertools.permutations(range(3)):
            sg=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));V=a.poly(a.C.constant(sg))
            for i,j in enumerate(perm):V=mul(V,E[rows[i]][j])
            D=c.add(D,V)
        records.append({'actual_three_rows':rows,'actual_exact_specialized_determinant':a.encode(D)})
    F=a.decode(records[0]['actual_exact_specialized_determinant'])[0]
    def cinv(P):
        assert P and all(not mo[0]and not mo[1]and not mo[2]and not mo[3]for mo in P.to_dict());V=c.inv(a.poly(P));assert V[1].is_constant();return a.bound(V[0]/V[1].leading_coefficient())
    def div(A,B):
        R=c.red(A);Q=a.z;d=int(B.degrees()[0]);iv=cinv(coefficient(a,B,0,d))
        while R and int(R.degrees()[0])>=d:
            dr=int(R.degrees()[0]);t=c.red(prod(coefficient(a,R,0,dr),iv));term=a.bound(t*m**(dr-d));Q=c.red(a.bound(Q+term));R=c.red(a.bound(R-prod(term,B)))
        assert not c.red(a.bound(prod(Q,B)+R-A));return Q,R
    stripped=[]
    for G in gates:
        if int(G.degrees()[0])<=0:continue
        while int(F.degrees()[0])>=int(G.degrees()[0]):
            Q,R=div(F,G)
            if R:break
            stripped.append(str(G));F=Q
    assert int(F.degrees()[0])==5
    def bezout(A,B):
        AA,BB=A,B;u,v,uu,vv=a.o,a.z,a.z,a.o
        while BB:
            Q,R=div(AA,BB);AA,BB=BB,R;u,uu=uu,c.red(a.bound(u-prod(Q,uu)));v,vv=vv,c.red(a.bound(v-prod(Q,vv)))
        assert not c.red(a.bound(prod(u,A)+prod(v,B)-AA));return AA,u,v
    gateproof=[]
    for G in gates:
        D,u,v=bezout(F,G);assert int(D.degrees()[0])<=0;N,C=c.fieldnorm(D);assert N.is_constant()and N;gateproof.append({'actual_gate':str(G),'actual_gcd':str(D),'actual_bezout_first':str(u),'actual_bezout_second':str(v),'actual_nonzero_numeric_k_norm':str(N)})
    new=[]
    for rec in records[1:]:
        G=a.decode(rec['actual_exact_specialized_determinant'])[0];D,u,v=bezout(F,G);assert int(D.degrees()[0])==0;N,C=c.fieldnorm(D);assert N.is_constant()and N;new.append({'actual_three_rows':rec['actual_three_rows'],'actual_gcd':str(D),'actual_bezout_first':str(u),'actual_bezout_second':str(v),'actual_nonzero_numeric_k_norm':str(N)})
    extra=sum(len(fmpq_mpoly(t,a.C).to_dict())for rec in new+gateproof for key,t in rec.items()if key in['actual_bezout_first','actual_bezout_second','actual_gcd']);assert refs+inp+extra<=100000
    return finish(a,st,{'actual_specialized_parent_x_y':[3,5],'actual_specialized_four_by_three_matrix':[[a.encode(F)for F in row]for row in E],'actual_specialized_known_parent_gates':list(map(str,gates)),'actual_specialized_four_three_minors':records,'actual_removed_first_minor_known_parent_gate_factors':stripped,'actual_nonconstant_first_minor_after_known_parent_gate_removal':str(F),'actual_all_parent_gate_coprimality_Bezout_proofs':gateproof,'actual_new_minor_coprimality_Bezout_proofs':new,'actual_all_unreduced_reference_terms':refs,'actual_all_input_and_weight_terms':inp+extra,'entire_closed_x_three_y_five_all_m_original_AS_empty':True,'new_formal_minors_give_strict_closed_subset_of_adopted_formal_parent_support':True})
