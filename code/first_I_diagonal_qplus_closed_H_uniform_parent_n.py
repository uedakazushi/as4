"""One extra global positive parent row and a uniform monic n-six cover.
No inverse of a parent-dependent unknown norm is used.
"""
import hashlib,itertools,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_formal_parent_minor_source import invariant_arithmetic
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
from verify_first_I_diagonal_qplus_closed_H_additional_parent_minor import CERT as BASE251
from verify_first_I_diagonal_qplus_closed_H_r_squared_plus_one_unit import CERT as BASE250
from verify_first_I_diagonal_qplus_closed_H_formal_parent_minor import CERT as BASE249
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_global_fifth_parent_row_five_primitive_leading_QQ_weights_uniform_monic_n_six.json.gz'

def matched_parent_sources(previous):
    chain=[]
    for path,key in[(BASE251,'fresh251_whole_strict_four_formal_parent_minors_and_x_three_y_five_all_m_AS_empty_sha256'),(BASE250,'fresh250_whole_closed_actual_r_squared_plus_one_AS_empty_global_parent_unit_sha256'),(BASE249,'fresh249_whole_formal_proper_parent_support_rank_two_unique_phase_sha256')]:
        value=archive(path);digest=hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert previous[key]==digest;chain.append({'path':path,'key':key,'sha256':digest});previous=value
    return archive(BASE249),archive(BASE250),chain

def fifth_global_positive_row(parent249,parent250,fixed):
    st=time.monotonic();signal.alarm(120);chart=parent249['fresh_genuine_actual_J_mR_Cayley_parent_chart_two_way_graphs'];base=parent249['fresh_three_literal_positive_parent_rows_all27_original_phase_backmaps'];extra=parent250['fresh_extra_original6_actual_J_positive_even_odd_source'];c=invariant_arithmetic(chart);a=c.a;table={i:list(map(a.decode,row))for i,row in zip(list(range(10))+[14,15],base['actual_selected_twelve_quadratic_source'])};ee=[[a.decode(t)for t in row]for row in extra['actual_normalized_two_original6_parity_rows']];table.update({12:ee[0],13:ee[1]});inds=sorted(table);assert inds==fixed['actual_general_source_parity_indices'];O=[table[i]for i in inds];W=list(map(a.decode,fixed['actual_literal_new_global_parent_row_positive_weights']));T=list(map(a.decode,fixed['actual_literal_new_global_parent_phase_row']));assert len(W)==14 and len(T)==9 and all(not F[0]for j,F in enumerate(T)if j not in[1,2,6]);inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in O+[W,T]for F in row);refs=0
    for wi in W:a.unit(wi[1])
    for j,F in enumerate(T):
        S=a.Z
        for wi,row in zip(W,O):
            if not wi[0]or not row[j][0]:continue
            V=a.mul(wi,row[j]);refs+=len(V[0].to_dict())+len(V[1].to_dict());assert refs+inp<=100000;S=c.add(S,c.norm(V))
        assert not c.sub(S,F)[0]
    return finish(a,st,{'actual_original_fourteen_quadratic_source':[[a.encode(F)for F in row]for row in O],'actual_literal_positive_weights':list(map(a.encode,W)),'actual_additional_necessary_phase_row':list(map(a.encode,T)),'actual_new_parent_row':list(map(a.encode,[T[j]for j in[1,2,6]])),'actual_all9_full_k2_backmaps_exact':True,'actual_all_unreduced_reference_terms':refs,'actual_source_weights_targets_input_terms':inp})

def append_original_parent_fifth_row(previous,positive):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();old=arithmetic(('m','x','y','w','k'));source=previous['fresh_genuine_original_parent_four_necessary_rows_all12_full_positive_unit_backmaps'];R=[[a.decode(t)for t in row]for row in source['actual_primitive_four_by_three_original_parent_matrix']];C=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_known_parent_unit_column_scales']];mg=a.norm(n*r-r*r-r-1,r);xg=a.norm((r-1)*(s-1),(r+1)*(s+1));yg=a.norm((r-1)**2,(r+1)**2);cache={}
    def sub(P):
        key=str(P)
        if key in cache:return cache[key]
        out=a.Z
        for em in range(max(0,int(P.degrees()[0])),-1,-1):
            Qm=coefficient(old,P,0,em);middle=a.Z
            for ex in range(max(0,int(Qm.degrees()[1])),-1,-1):
                Qx=coefficient(old,Qm,1,ex);inside=a.Z
                for ey in range(max(0,int(Qx.degrees()[2])),-1,-1):
                    Qy=coefficient(old,Qx,2,ey);N=a.z
                    for mo,v in Qy.to_dict().items():
                        mm,xx,yy,ww,kk=map(int,mo);assert mm==xx==yy==ww==0;N=a.bound(N+v*k**kk)
                    inside=c.add(c.mul(inside,yg),a.poly(N))
                middle=c.add(c.mul(middle,xg),inside)
            out=c.add(c.mul(out,mg),middle)
        cache[key]=out;return out
    mapped=[]
    for text in positive['actual_new_parent_row']:
        N,D=old.decode(text);NN,DD=sub(N),sub(D);assert c.unit(DD[0]);mapped.append(c.mul(NN,c.inv(DD)))
    rr=[c.mul(F,c.inv(a.poly(G)))for F,G in zip(mapped,C)];rr,W=c.normalize(rr,[a.O]);assert all(F[1]==a.o for F in rr);scale=W[0];inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for F in mapped+rr+[scale])+sum(len(G.to_dict())for G in C);refs=0
    for F,G,H in zip(mapped,C,rr):
        L=a.mul(scale,F);Q=a.mul(H,a.poly(G));refs+=sum(len(V.to_dict())for V in L+Q);assert refs+inp<=100000;assert not c.sub(c.norm(L),c.norm(Q))[0]
    R.append(rr)
    return finish(a,st,{'actual_original_parent_new_row_before_unit_scales':list(map(a.encode,mapped)),'actual_new_row_scale':a.encode(scale),'actual_preserved_known_parent_column_scales':list(map(str,C)),'actual_primitive_five_by_three_original_parent_matrix':[[a.encode(F)for F in row]for row in R],'actual_all3_original_parent_row_unit_backmaps_exact':True,'actual_all_unreduced_reference_terms':refs,'actual_input_terms':inp})

def extra_original_parent_minors(matrix,triples):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;R=[[a.decode(t)for t in row]for row in matrix['actual_primitive_five_by_three_original_parent_matrix']];refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row);records=[]
    for rows in triples:
        D=a.Z
        for perm in itertools.permutations(range(3)):
            sg=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));V=a.poly(a.C.constant(sg))
            for i,j in enumerate(perm):
                raw=a.mul(V,R[rows[i]][j]);refs+=len(raw[0].to_dict())+len(raw[1].to_dict());assert refs+inp<=100000;V=c.norm(raw)
            D=c.add(D,V)
        assert D[1]==a.o;records.append({'actual_three_rows':rows,'actual_expanded_minor':a.encode(D)})
    assert refs+inp+sum(len(a.decode(rec['actual_expanded_minor'])[0].to_dict())for rec in records)<=100000
    return finish(a,st,{'actual_minor_records':records,'actual_all_unreduced_reference_terms':refs,'actual_matrix_input_terms':inp})

def five_parent_scalar_and_primitive_LC_source(previous,newminor,oldminor):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;oldrecords=previous['fresh_two_primitive_original_parent_five_degree_scalar_necessities']['actual_two_primitive_scalar_records'];P=[a.bound(fmpq_mpoly(rec['actual_primitive_necessary_parent_scalar'],a.C))for rec in oldrecords];new={tuple(rec['actual_three_rows']):rec for rec in newminor['actual_minor_records']+oldminor['actual_minor_records']};refs=0;inp=sum(len(F.to_dict())for F in P);records=[]
    for rows in[(0,1,4),(1,2,3),(0,2,4)]:
        rec=new[rows];D=a.decode(rec['actual_expanded_minor']);F=D[0];inp+=len(F.to_dict());U=a.o
        for G in c.actual_parent_monic_factors:
            while F and any(mo[j]for mo in F.to_dict()for j in range(4)):
                Q,R=divmod(F,G);a.bound(Q);a.bound(R)
                if c.red(R):break
                Q=c.red(Q);V=a.pmul(Q,G);refs+=len(V.to_dict());assert refs+inp<=100000;assert not c.red(V-F);F=Q;U=a.pmul(U,G)
        a.unit(U);P.append(F);records.append({'actual_three_rows':rows,'actual_full_native_minor':a.encode(D),'actual_removed_known_parent_AS_unit_factor':str(U),'actual_primitive_necessary_parent_scalar':str(F)})
    L=[];UU=[]
    for F in P:
        LC=coefficient(a,F,0,int(F.degrees()[0]));G=LC;unit=a.o
        for H in c.actual_parent_monic_factors:
            while G and any(mo[j]for mo in G.to_dict()for j in range(4)):
                Q,R=divmod(G,H);a.bound(Q);a.bound(R)
                if c.red(R):break
                Q=c.red(Q);V=a.pmul(Q,H);refs+=len(V.to_dict());assert refs+inp<=100000;assert not c.red(V-G);G=Q;unit=a.pmul(unit,H)
        a.unit(unit);qq=G.leading_coefficient();G=a.bound(G/qq);unit=a.bound(unit*qq);assert not c.red(a.pmul(G,unit)-LC);L.append(G);UU.append(unit)
    resultterms=sum(len(F.to_dict())for F in P+L+UU);assert refs+inp+resultterms<=100000
    return finish(a,st,{'actual_five_original_parent_scalar_sources':list(map(str,P)),'actual_parent_n_degrees':[int(F.degrees()[0])for F in P],'actual_three_additional_unit_primitive_scalar_records':records,'actual_known_parent_unit_removed_from_each_LC':list(map(str,UU)),'actual_primitive_parent_n_leading_coefficients':list(map(str,L)),'actual_all_unreduced_reference_terms':refs,'actual_source_and_result_terms':inp+resultterms})

def global_parent_n_monic(source,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_five_original_parent_scalar_sources']];D=source['actual_parent_n_degrees'];U=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_known_parent_unit_removed_from_each_LC']];L=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_primitive_parent_n_leading_coefficients']];T=a.bound(fmpq_mpoly(fixed['actual_known_parent_AS_unit_leading_target'],a.C));assert T==(s*(s-1)*(s+1)*r*(r-1)*(r+1)*(r*r+1)*(s-r)*(s-r*r))**2;a.unit(T);W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_literal_five_primitive_n_leading_QQ_weights']];assert len(P)==len(W)==5;inp=sum(len(F.to_dict())for F in P+U+L+W+[T]);refs=0;rawLC=a.z
    for wi,li in zip(W,L):
        V=a.pmul(wi,li);refs+=len(V.to_dict());assert refs+inp<=100000;rawLC=a.bound(rawLC+V)
    assert c.red(rawLC)==T;qf,rem=divmod(rawLC-T,k*k+2*k-1);a.bound(qf);assert not rem and a.pmul(qf,k*k+2*k-1)==rawLC-T;H=a.Z;weights=[];degree=max(D);assert degree==fixed['actual_maximum_parent_n_degree']==6
    for F,wi,Ui,di in zip(P,W,U,D):
        assert c.unit(Ui);ww=c.mul(a.poly(wi),c.inv(a.poly(Ui)));weights.append(ww);shift=a.bound(F*n**(degree-di));V=a.mul(ww,a.poly(shift));refs+=len(V[0].to_dict())+len(V[1].to_dict());assert refs+inp<=100000;H=c.add(H,c.norm(V))
    assert all(not mo[0]and not mo[3]for mo in H[1].to_dict());LC=coefficient(a,H[0],0,degree);assert not c.sub(c.norm((LC,H[1])),a.poly(T))[0];F=H[0];UU=a.o
    for G in c.actual_parent_monic_factors:
        while F and any(mo[j]for mo in F.to_dict()for j in range(4)):
            Q,R=divmod(F,G);a.bound(Q);a.bound(R)
            if c.red(R):break
            Q=c.red(Q);V=a.pmul(Q,G);refs+=len(V.to_dict());assert refs+inp<=100000;assert not c.red(V-F);F=Q;UU=a.pmul(UU,G)
    a.unit(UU);d=int(F.degrees()[0]);assert d==6;LC=coefficient(a,F,0,d);assert c.unit(LC);monic=[c.mul(a.poly(coefficient(a,F,0,j)),c.inv(a.poly(LC)))for j in range(d+1)];assert monic[-1]==a.O;assert all(not mo[0]and not mo[3]for C in monic for V in C for mo in V.to_dict());allresult=sum(len(V.to_dict())for C in monic for V in C)+len(H[0].to_dict())+len(H[1].to_dict())+len(F.to_dict())+len(qf.to_dict())+len(UU.to_dict());assert refs+inp+allresult<=100000
    return finish(a,st,{'actual_five_parent_scalar_sources':list(map(str,P)),'actual_parent_n_degrees':D,'actual_unit_removed_from_each_LC':list(map(str,U)),'actual_primitive_LC_source':list(map(str,L)),'actual_literal_QQ_LC_weights':list(map(str,W)),'actual_known_parent_AS_unit_LC_target':str(T),'actual_full_unreduced_LC_sum':str(rawLC),'actual_full_k_minpoly_LC_correction':str(qf),'actual_whole_polynomial_positive_weights':list(map(a.encode,weights)),'actual_whole_positive_parent_polynomial':a.encode(H),'actual_removed_known_parent_AS_unit_content':str(UU),'actual_primitive_necessary_parent_polynomial':str(F),'actual_parent_n_degree':d,'actual_parent_n_leading_known_unit':str(LC),'actual_monic_parent_n_coefficients':list(map(a.encode,monic)),'actual_all_reference_terms':refs,'actual_all_input_and_result_terms':inp+allresult,'global_H_zero_original_AS_parent_n_satisfies_uniform_monic_six_relation_over_base_units':True,'closed_simultaneous_leading_exceptions_also_have_at_most_six_parent_n_candidates':True})
