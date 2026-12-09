"""Native original-parent minors and a dimension-one necessary H0 chart.

Two polynomial Bezout fibres prove ordinary formal-resultant nonvanishing
and finite simultaneous-leading-coefficient support; no generic AS
conclusion is extrapolated from a finite set of parameter points.
"""
import itertools,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_original_parent_two_five_degree_scalars_two_univariate_Bezout_dimension_one_parameters.json.gz'

def original_parent_four_rows(previous):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();old=arithmetic(('m','x','y','w','k'));src=previous['fresh_single_additional_global_parent_row_all9_full_k2_positive_backmaps'];A=[[old.decode(F)for F in row]for row in src['actual_four_by_three_parent_matrix']];mg=a.norm(n*r-r*r-r-1,r);xg=a.norm((r-1)*(s-1),(r+1)*(s+1));yg=a.norm((r-1)**2,(r+1)**2);cache={}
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
    R=[];rowunits=[];mappedA=[]
    for row in A:
        mapped=[]
        for N,D in row:
            NN,DD=sub(N),sub(D);assert c.unit(DD[0]);mapped.append(c.mul(NN,c.inv(DD)))
        mappedA.append(mapped);rr,W=c.normalize(mapped,[a.O]);R.append(rr);rowunits.append(W[0])
    colunits=[]
    for j in range(3):
        U=a.o
        for G in c.actual_parent_monic_factors:
            while any(row[j][0]for row in R):
                vals=[]
                for row in R:
                    Q,rem=divmod(row[j][0],G);a.bound(Q);a.bound(rem)
                    if c.red(rem):break
                    Q=c.red(Q);assert not c.red(a.pmul(Q,G)-row[j][0]);vals.append(a.poly(Q))
                if len(vals)!=len(R):break
                U=a.pmul(U,G)
                for row,V in zip(R,vals):row[j]=V
        a.unit(U);colunits.append(U)
    for i,row in enumerate(R):R[i],W=c.normalize(row,[a.O]);rowunits[i]=c.mul(rowunits[i],W[0])
    inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in A+mappedA+R for F in row)+sum(len(F[0].to_dict())+len(F[1].to_dict())for F in rowunits)+sum(len(F.to_dict())for F in colunits);refs=0
    for i,row in enumerate(R):
        for j,F in enumerate(row):
            L=a.mul(rowunits[i],mappedA[i][j]);Q=a.mul(F,a.poly(colunits[j]));refs+=sum(len(P.to_dict())for P in L+Q);assert refs+inp<=100000;assert not c.sub(c.norm(L),c.norm(Q))[0]
    return finish(a,st,{'actual_source_four_by_three_genuine_Cayley_parent_matrix':src['actual_four_by_three_parent_matrix'],'actual_genuine_original_parent_graphs':{'m':a.encode(mg),'x':a.encode(xg),'y':a.encode(yg)},'actual_four_by_three_original_parent_matrix_before_unit_normalization':[[a.encode(F)for F in row]for row in mappedA],'actual_primitive_four_by_three_original_parent_matrix':[[a.encode(F)for F in row]for row in R],'actual_known_parent_unit_row_scales':list(map(a.encode,rowunits)),'actual_known_parent_unit_column_scales':list(map(str,colunits)),'actual_all12_full_original_parent_positive_unit_backmaps_exact':True,'actual_all_unreduced_reference_terms':refs,'actual_source_matrices_and_unit_scales_input_terms':inp})

def two_expanded_original_parent_minors(matrix,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;R=[[a.decode(F)for F in row]for row in matrix['actual_primitive_four_by_three_original_parent_matrix']];refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row)+sum(len(fmpq_mpoly(t,a.C).to_dict())for t in matrix['actual_known_parent_unit_column_scales']);records=[];triples=fixed['actual_selected_two_minor_row_triples'];assert triples==[[0,1,2],[0,1,3]]
    for rows in triples:
        D=a.Z
        for perm in itertools.permutations(range(3)):
            sg=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));V=a.poly(a.C.constant(sg))
            for i,j in enumerate(perm):
                raw=a.mul(V,R[rows[i]][j]);refs+=len(raw[0].to_dict())+len(raw[1].to_dict());assert refs+inp<=100000;V=c.norm(raw)
            D=c.add(D,V)
        assert D[1]==a.o;records.append({'actual_three_rows':rows,'actual_expanded_minor':a.encode(D)})
    assert refs+inp+sum(len(a.decode(rec['actual_expanded_minor'])[0].to_dict())for rec in records)<=100000
    return finish(a,st,{'actual_minor_records':records,'actual_all_unreduced_reference_terms':refs,'actual_matrix_and_column_units_input_terms':inp,'actual_two_original_parent_minors_AS_necessary_at_all_points':True})

def two_primitive_parent_scalars(minors,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;records=[];refs=0;inp=0
    for rec in minors['actual_minor_records']:
        D=a.decode(rec['actual_expanded_minor']);assert D[1]==a.o;F=D[0];inp+=len(F.to_dict());U=a.o
        for G in c.actual_parent_monic_factors:
            while F and any(mo[0]or mo[1]or mo[2]or mo[3]for mo in F.to_dict()):
                Q,R=divmod(F,G);a.bound(Q);a.bound(R)
                if c.red(R):break
                Q=c.red(Q);V=a.pmul(Q,G);refs+=len(V.to_dict());assert refs+inp<=100000;assert not c.red(V-F);F=Q;U=a.pmul(U,G)
        a.unit(U);d=int(F.degrees()[0]);assert d==fixed['actual_parent_n_degree']==5;LC=coefficient(a,F,0,d);records.append({'actual_three_rows':rec['actual_three_rows'],'actual_raw_native_minor':a.encode(D),'actual_removed_known_parent_AS_unit_factor':str(U),'actual_primitive_necessary_parent_scalar':str(F),'actual_parent_n_degree':d,'actual_parent_n_leading_coefficient':str(LC)})
    outputterms=sum(len(fmpq_mpoly(rec[key],a.C).to_dict())for rec in records for key in['actual_removed_known_parent_AS_unit_factor','actual_primitive_necessary_parent_scalar','actual_parent_n_leading_coefficient']);assert refs+inp+outputterms<=100000
    return finish(a,st,{'actual_two_primitive_scalar_records':records,'actual_all_unreduced_reference_terms':refs,'actual_all_source_and_output_terms':inp+outputterms})

def two_univariate_Bezout_fibres(scalars,fixed):
    st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();P=[a.bound(fmpq_mpoly(rec['actual_primitive_necessary_parent_scalar'],a.C))for rec in scalars['actual_two_primitive_scalar_records']];LC=[coefficient(a,F,0,5)for F in P];assert fixed['actual_common_leading_known_unit_s_r_powers']==[5,5];U=s**5*r**5;a.unit(U);A=[]
    for L in LC:
        Q,R=divmod(L,U);a.bound(Q);a.bound(R);assert not R and a.pmul(Q,U)==L;A.append(Q)
    assert fixed['actual_LC_s_degree']==6 and fixed['actual_LC_plane_total_degree']==8;assert all(int(F.degrees()[1])==6 and max(int(mo[1])+int(mo[2])for mo in F.to_dict())==8 for F in A);coeff=[coefficient(a,F,1,6)for F in A];diff=c.red(a.bound(coeff[0]-coeff[1]));assert diff and all(not mo[j]for mo in diff.to_dict()for j in range(4));di=c.actual_numeric_field_constant_inverse(diff);assert c.red(a.pmul(diff,di))==a.o;refs=0;inp=sum(len(F.to_dict())for F in P+LC+A+coeff+[U,diff,di])
    def prod(F,G):
        nonlocal refs
        V=a.pmul(F,G);refs+=len(V.to_dict());assert refs+inp<=100000;return V
    def subst(P,values):
        V=a.z
        for mo,q in P.to_dict().items():
            term=a.C.constant(q)
            for j,e in enumerate(mo):term=prod(term,values.get(j,a.C.gens()[j])**int(e))
            V=a.bound(V+term)
        return c.red(V)
    def div(A,B,var):
        R=c.red(A);Q=a.z;d=int(B.degrees()[var]);lc=coefficient(a,B,var,d);iv=c.actual_numeric_field_constant_inverse(lc)
        while R and int(R.degrees()[var])>=d:
            dr=int(R.degrees()[var]);term=a.bound(c.red(prod(coefficient(a,R,var,dr),iv))*a.C.gens()[var]**(dr-d));Q=c.red(a.bound(Q+term));R=c.red(a.bound(R-prod(term,B)))
        assert not c.red(a.bound(prod(Q,B)+R-A));return Q,R
    def bezout(A,B,var):
        AA,BB=A,B;u,v,uu,vv=a.o,a.z,a.z,a.o
        while BB:
            Q,R=div(AA,BB,var);AA,BB=BB,R;u,uu=uu,c.red(a.bound(u-prod(Q,uu)));v,vv=vv,c.red(a.bound(v-prod(Q,vv)))
        full=a.bound(prod(u,A)+prod(v,B)-AA);assert not c.red(full);assert AA and all(not mo[j]for mo in AA.to_dict()for j in range(4));iv=c.actual_numeric_field_constant_inverse(AA);qf,rem=divmod(full,k*k+2*k-1);a.bound(qf);assert not rem;assert a.pmul(qf,k*k+2*k-1)==full
        return {'actual_gcd':str(AA),'actual_numeric_inverse':str(iv),'actual_bezout_first':str(u),'actual_bezout_second':str(v),'actual_full_original_k_minpoly_correction':str(qf)}
    assert fixed['actual_LC_specialization_r']==2;As=[subst(F,{2:a.C.constant(2)})for F in A];assert all(int(F.degrees()[1])==6 for F in As);gc=bezout(As[0],As[1],1)
    assert fixed['actual_scalar_specialization_s_r']==[3,2];Ps=[subst(F,{1:a.C.constant(3),2:a.C.constant(2)})for F in P];assert all(int(F.degrees()[0])==5 for F in Ps);gp=bezout(Ps[0],Ps[1],0)
    allproofpolys=list(As)+list(Ps)+[fmpq_mpoly(t,a.C)for rec in[gc,gp]for t in rec.values()];assert refs+inp+sum(len(F.to_dict())for F in allproofpolys)<=100000
    return finish(a,st,{'actual_two_global_native_primitive_parent_scalar_sources':list(map(str,P)),'actual_both_n_degrees':[5,5],'actual_original_n_leading_coefficients':list(map(str,LC)),'actual_removed_known_parent_unit_leading_factor':str(U),'actual_primitive_bivariate_leading_coefficients':list(map(str,A)),'actual_both_LC_plane_total_degrees':[8,8],'actual_leading_s_degree6_coefficients':list(map(str,coeff)),'actual_numeric_difference_of_s_leading_coefficients':str(diff),'actual_numeric_difference_inverse':str(di),'actual_r_two_specialized_primitive_LC_pair':list(map(str,As)),'actual_r_two_s_univariate_LC_Bezout':gc,'actual_s_three_r_two_specialized_n_polynomial_pair':list(map(str,Ps)),'actual_s_three_r_two_n_univariate_Bezout':gp,'actual_all_unreduced_reference_terms':refs,'actual_all_input_and_weight_terms':inp+sum(len(F.to_dict())for F in allproofpolys),'formal_n_resultant_of_two_primitive_parent_scalars_nonzero_each_actual_k_branch':True,'simultaneous_LC_zero_parent_plane_support_finite_at_most64_per_k_branch':True,'entire_closed_H_zero_normalized_necessary_parameter_phase_chart_dimension_at_most_one':True})
