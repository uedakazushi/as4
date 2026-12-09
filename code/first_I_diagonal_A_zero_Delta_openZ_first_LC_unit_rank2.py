"""Proper Delta=0,Z-unit: exclude the first quadratic leading-zero locus.

All rational maps and original coefficient identities are recomputed.  The
closed-locus proof uses fixed full QQ weights, never a discovery matrix.
"""
import json,time,resource,signal
from flint import fmpq_mpoly,fmpq_poly,fmpq
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive

def scalar_Delta_graphs():
    st=time.monotonic();a=arithmetic(('k',));k,=a.C.gens();t=k*k+1;C=t*t-4;R=t*t+2*t-4;P3=t**3+4*t*t+2*t-8
    A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k
    assert a.bound(a.pmul(t,R)-a.pmul(t+2,C))==8*a.o
    assert a.bound(a.pmul(A,R)-a.pmul(B,C))==-a.pmul(a.pmul(t,t-2),P3)
    qminus=k*k-2*k-1;qplus=k*k+2*k-1;Qbase=t*t-8*t+8
    assert a.pmul(qminus,qplus)==Qbase
    return {'actual_t_text':str(t),'actual_C_text':str(C),'actual_R_text':str(R),'actual_P3_text':str(P3),'actual_Qbase_text':str(Qbase),'all_three_full_scalar_graph_identities_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def fixed_closed_LC_zero_P_identity(previous,weights):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','k'));h,k=a.C.gens();old=arithmetic(('h','p','k'))
    def project(text):
        P=fmpq_mpoly(text,old.C);assert all(not m[1]for m in P.to_dict())
        return a.bound(a.C.from_dict({(int(m[0]),int(m[2])):q for m,q in P.to_dict().items()}))
    sources=[project(r['actual_poly_text'])for r in previous['records']if r['kind']=='actual_necessary']
    assert [r['source_index']for r in previous['records']if r['kind']=='actual_necessary']==weights['source_order']==[1,11,2,5,6]
    P=project(next(r['actual_poly_text']for r in previous['records']if r['kind']=='actual_P_unit'))
    W=[a.bound(fmpq_mpoly(s,a.C))for s in weights['actual_positive_weights']];assert len(W)==len(sources)
    hi,ki=weights['actual_target_h_k_unit_powers'];assert hi==ki==0
    total=a.z
    for S,w in zip(sources,W):total=a.bound(total+a.pmul(S,w))
    assert total==P;signal.alarm(0);assert time.monotonic()-st<120
    return {'all_original_closed_LC_zero_full_QQ_positive_P_coefficients_exact':True,'all_closed_proper_Delta_zero_Z_unit_first_LC_zero_AS_empty':True,'actual_source_order':weights['source_order'],'actual_original_source_texts':list(map(str,sources)),'actual_P_unit_text':str(P),'actual_positive_weights':list(map(str,W)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def rank_two_patch(physical,closed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','k'));h,p,k=a.C.gens();a.units=[fmpq_mpoly(s,a.C)for s in physical['working_unit_texts']]
    J=a.bound(fmpq_mpoly(closed['actual_LC_p_linear_factor_text'],a.C));a.units.append(J)
    reference=next(r for r in physical['records']if r['source_index']==1);Q=a.bound(fmpq_mpoly(reference['actual_source_text'],a.C));LC=coefficient(a,Q,0,2);a.unit(LC);monic=a.norm(Q,LC);assert coefficient(a,monic[0],0,2)==monic[1]
    def reduce(F):
        steps=[]
        while F[0]and F[0].degrees()[0]>=2:
            before=F;d=int(F[0].degrees()[0]);w=a.mul(a.norm(coefficient(a,F[0],0,d),F[1]),a.poly(h**(d-2)));F=a.sub(F,a.mul(w,monic));assert a.add(F,a.mul(w,monic))==before;steps.append({'actual_reference_monic_h2_weight':a.encode(w),'actual_new_fraction':a.encode(F)})
        a.unit(F[1]);assert all(not m[0]for m in F[1].to_dict());return F,steps
    records=[]
    initial=[(-1,'actual_original_reference_H3',a.decode(physical['actual_monic_h3_fraction']))]+[(r['source_index'],r['kind'],a.poly(a.bound(fmpq_mpoly(r['actual_source_text'],a.C))))for r in physical['records']]
    for idx,kind,F in initial:
        original=F;F,steps=reduce(F);records.append({'source_index':idx,'kind':kind,'actual_original_fraction':a.encode(original),'actual_positive_h2_divisions':steps,'actual_final_h_linear_fraction':a.encode(F)})
    actions=[]
    for exponent in [0,1]:
        F,steps=reduce(a.poly(h**(exponent+1)));actions.append({'basis_exponent':exponent,'actual_true_h_action_fraction':a.encode(F),'actual_positive_h2_divisions':steps})
    f0=a.norm(coefficient(a,monic[0],0,0),monic[1]);f1=a.norm(coefficient(a,monic[0],0,1),monic[1]);M=[[a.norm(coefficient(a,a.decode(actions[j]['actual_true_h_action_fraction'])[0],0,i),a.decode(actions[j]['actual_true_h_action_fraction'])[1])for j in range(2)]for i in range(2)]
    for i in range(2):
        for j in range(2):assert a.total([a.total(a.mul(M[i][q],M[q][j])for q in range(2)),a.mul(f1,M[i][j]),f0 if i==j else a.Z])==a.Z
    signal.alarm(0);assert time.monotonic()-st<120
    return {'first_actual_quadratic_LC_is_AS_unit_on_entire_proper_Delta_zero_Z_unit_patch':True,'actual_J_AS_unit_text':str(J),'actual_reference_h2_text':str(Q),'actual_reference_base_unit_LC_text':str(LC),'actual_reference_monic_h2_fraction':a.encode(monic),'actual_base_localization_unit_texts':[str(z)for z in a.units if all(not m[0]for m in z.to_dict())],'actual_all_H3_and_twelve_Nec_P_h_linear_frames':records,'actual_true_h_action':actions,'actual_true_h_action_satisfies_monic_h2_all_four_entries':True,'free_base_rank':2,'all_closed_fixed_p_kappa_normalized_AS_fiber_bound_both_u_per_sign':4,'scope':'ONLY proper Delta=0,Z nonzero. J unit proved by closed-locus exclusion first. All remaining original necessities/P unit/physical working units still filters. No global proper J unit, no AS sufficiency or entire Delta-zero exclusion.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def delta_openZ_sources(previous):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic()
    def timed(s,f):raise TimeoutError('stage120')
    signal.signal(signal.SIGALRM,timed);signal.alarm(120)
    a=arithmetic(('h','p','t','k'));h,p,t,k=a.C.gens();old=arithmetic(('h','p','s','k'));x=previous;Q2=k*k-t+1;C=t*t-4;R=t*t+2*t-4;P3=t**3+4*t*t+2*t-8;Qbase=t*t-8*t+8;a.units=[t,t-1,t-2,t+2,C,R,P3,Qbase];ob=a.bound;maxweight=0
    def bound(P):
     nonlocal maxweight
     ob(P)
     for mo in P.to_dict():
      w=2*int(mo[2])+int(mo[3]);maxweight=max(maxweight,w);assert w<=100,'original kappa weighted degree exceeds 100: '+str(w)
     return P
    a.bound=bound;sf=a.norm(C,R)
    def kr(P):
     before=P;W=a.z
     while P and P.degrees()[3]>=2:
      d=int(P.degrees()[3]);q=a.pmul(coefficient(a,P,3,d),k**(d-2));P=a.bound(P-a.pmul(q,Q2));W=a.bound(W+q)
     assert a.bound(P+a.pmul(W,Q2))==before;return P
    def pullback(text):
     P=fmpq_mpoly(text,old.C)
     if not P:return a.Z,{'actual_s_degree':-1}
     ds=int(P.degrees()[2]);groups=[]
     for j in range(ds+1):groups.append(kr(a.bound(a.C.from_dict({(int(m[0]),int(m[1]),0,int(m[3])):q for m,q in P.to_dict().items()if m[2]==j}))))
     hor=a.Z
     for G in reversed(groups):hor=a.add(a.mul(hor,sf),a.poly(G))
     Cp=[a.o];Rp=[a.o]
     for j in range(ds):Cp.append(a.pmul(Cp[-1],C));Rp.append(a.pmul(Rp[-1],R))
     raw=a.z
     for j,G in enumerate(groups):raw=a.bound(raw+a.pmul(G,a.pmul(Cp[j],Rp[ds-j])))
     assert hor==a.norm(raw,Rp[ds]);a.unit(hor[1]);return hor,{'actual_s_degree':ds,'actual_cleared_image_text':str(raw),'actual_denominator_text':str(Rp[ds])}
    unitmaps=[];records=[];status='RUNNING';error=None
    def normal(F):
     before=F;U=a.o
     for z in a.units:
      while F[0]and not F[0].is_constant()and not F[0]%z:F=a.norm(F[0]//z,F[1]);U=a.pmul(U,z)
     assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    try:
     for text in x['working_unit_texts']:
      image,mapping=pullback(text);assert image[0];sc,ff=image[0].factor();back=a.C.constant(sc)
      for f,e in ff:
       for j in range(int(e)):back=a.pmul(back,f)
       fm=f/f.leading_coefficient()
       if fm not in a.units:a.units.append(fm)
      assert back==image[0];unitmaps.append({'actual_old_openZ_working_unit_text':text,'actual_image_fraction':a.encode(image),'actual_factors':[(str(f),int(e))for f,e in ff]})
     for z in [t+2*k-2,k*(t+2)-t]:
      if z not in a.units:a.units.append(z)
     H3,Hmap=pullback(x['actual_scaled_reference_H3_text']);H3,U=normal(H3);LC=a.norm(coefficient(a,H3[0],0,3),H3[1]);a.unit(LC[0]);a.unit(LC[1]);H=a.mul(H3,a.inv(LC));assert coefficient(a,H[0],0,3)==H[1]
     for r in x['records']:
      F,mapping=pullback(r['actual_scaled_source_text']);F,U=normal(F);assert F[0].degrees()[0]<=2;P=primitive(a,F[0]);records.append({'source_index':r['source_index'],'kind':'actual_P_unit'if r['source_index']==15 else'actual_necessary','actual_old_h_p_s_k_source_text':r['actual_scaled_source_text'],'actual_s_map':mapping,'actual_image_fraction':a.encode(F),'actual_removed_AS_unit_text':str(U),'actual_poly_text':str(P)});print('DELTA_ZERO_OPENZ_HPS_ROW',r['source_index'],P.degrees(),len(P.to_dict()),a.products,maxweight,round(time.monotonic()-st,3),flush=True)
     status='ALL_DELTA_ZERO_OPEN_Z_UNIT_ORIGINAL_HPS_M_ADIC_QUADRATIC_SOURCES_NATIVE_PASS'
    except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'type':type(e).__name__,'message':str(e)}
    finally:
     signal.alarm(0);out={'status':status,'error':error,'scope':'ONLY proper Delta=0 and Z nonzero AS; Hps206 M0-adic sources retain Z unit condition; do not infer Z global unit. Physical p=rc,h=M/p,s=1/r=C/R,t=kappa^2+1. No AS exclusion yet.','actual_s_fraction':a.encode(sf),'actual_reference_H3_fraction':a.encode(H3)if 'H3'in locals()else None,'actual_reference_H3_map':Hmap if 'Hmap'in locals()else None,'actual_monic_h3_fraction':a.encode(H)if 'H'in locals()else None,'actual_openZ_unit_maps':unitmaps,'working_unit_texts':list(map(str,a.units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'native_max_original_kappa_weighted_budget':maxweight,'seconds':time.monotonic()-st};print('DELTA_ZERO_OPENZ_HPS_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,maxweight,time.monotonic()-st,flush=True)

    assert out['error'] is None,out['error']
    return out

def physical_k_sources(previous):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic()
    def timed(s,f):raise TimeoutError('stage120')
    signal.signal(signal.SIGALRM,timed);signal.alarm(120)
    a=arithmetic(('h','p','k'));h,p,k=a.C.gens();old=arithmetic(('h','p','t','k'));x=previous;a.units=[];records=[];unitmaps=[];status='RUNNING';error=None
    def actual(P):
     P=old.bound(P)
     if not P:return a.z
     dt=int(P.degrees()[2]);groups=[a.bound(a.C.from_dict({(int(m[0]),int(m[1]),int(m[3])):q for m,q in P.to_dict().items()if m[2]==j}))for j in range(dt+1)];out=a.z
     for G in reversed(groups):out=a.bound(a.pmul(out,k*k+1)+G)
     raw=a.z
     for j,G in enumerate(groups):raw=a.bound(raw+a.pmul(G,a.bound((k*k+1)**j)))
     assert out==raw;return out
    def normal(P):
     before=P;U=a.o
     for z in a.units:
      while P and not P.is_constant()and not P%z:P=P//z;U=a.pmul(U,z)
     assert a.pmul(P,U)==before;a.unit(U);return primitive(a,P)if P else P,U
    try:
     for text in x['working_unit_texts']:
      P=actual(fmpq_mpoly(text,old.C));assert P;sc,ff=P.factor();back=a.C.constant(sc)
      for f,e in ff:
       for j in range(int(e)):back=a.pmul(back,f)
       fm=f/f.leading_coefficient()
       if fm not in a.units:a.units.append(fm)
      assert back==P;unitmaps.append({'actual_old_forward_t_unit_text':text,'actual_original_k_unit_text':str(P),'actual_factors':[(str(f),int(e))for f,e in ff]})
     HF=old.decode(x['actual_reference_H3_fraction']);HN=actual(HF[0]);HD=actual(HF[1]);a.unit(HD);HN,U=normal(HN);LC=coefficient(a,HN,0,3);a.unit(LC);H=a.norm(HN,LC);assert coefficient(a,H[0],0,3)==H[1]
     for r in x['records']:
      P=actual(fmpq_mpoly(r['actual_poly_text'],old.C));P,U=normal(P);sc,ff=P.factor();back=a.C.constant(sc);factors=[]
      for f,e in ff:
       for j in range(int(e)):back=a.pmul(back,f)
       factors.append({'actual_factor_text':str(f),'exponent':int(e),'degrees':list(map(int,f.degrees())),'terms':len(f.to_dict())})
      assert back==P;records.append({'source_index':r['source_index'],'kind':r['kind'],'actual_old_h_p_t_k_source_text':r['actual_poly_text'],'actual_source_text':str(P),'actual_removed_AS_unit_text':str(U),'actual_factors':factors,'numeric_scale':str(sc)});print('DELTA_OPENZ_PHYSICAL_K_ROW',r['source_index'],P.degrees(),len(P.to_dict()),[(z['degrees'],z['terms'],z['exponent'])for z in factors],a.products,round(time.monotonic()-st,3),flush=True)
     status='ALL_DELTA_ZERO_OPEN_Z_UNIT_ORIGINAL_PHYSICAL_K_H_QUADRATIC_SOURCES_NATIVE_PASS'
    except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'type':type(e).__name__,'message':str(e)}
    finally:
     signal.alarm(0);out={'status':status,'error':error,'scope':'ONLY proper Delta=0,Z nonzero; actual original kappa retained, no auxiliary kappa renaming. Forward t exactly substituted by kappa squared plus one and all actual polynomial products checked <=100. No AS exclusion yet.','actual_monic_h3_fraction':a.encode(H)if'H'in locals()else None,'actual_original_k_unit_maps':unitmaps,'working_unit_texts':list(map(str,a.units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('DELTA_OPENZ_PHYSICAL_K_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

    assert out['error'] is None,out['error']
    return out

def first_LC_zero_sources(previous):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic()
    def timed(s,f):raise TimeoutError('stage120')
    signal.signal(signal.SIGALRM,timed);signal.alarm(120)
    a=arithmetic(('h','p','k'));h,p,k=a.C.gens();x=previous;a.units=[fmpq_mpoly(s,a.C)for s in x['working_unit_texts']];rows={r['source_index']:fmpq_mpoly(r['actual_source_text'],a.C)for r in x['records']};LA=coefficient(a,rows[1],0,2);sc,ff=LA.factor();J=next(f for f,e in ff if f.degrees()[1]==1);other=LA//J;assert a.pmul(J,other)==LA;a.unit(other);A=coefficient(a,J,1,1);B=coefficient(a,J,1,0);assert a.bound(a.pmul(A,p)+B)==J;assert A.gcd(B).is_constant()
    def uni(P):return fmpq_poly([coefficient(a,P,2,j).leading_coefficient()if coefficient(a,P,2,j)else fmpq(0)for j in range(int(P.degrees()[2])+1)])
    g,al,be=uni(A).xgcd(uni(B));assert g==1
    def embed(q):return a.C.from_dict({(0,0,j):q[j]for j in range(len(q))if q[j]})
    assert a.bound(a.pmul(embed(al),A)+a.pmul(embed(be),B))==a.o;a.units +=[A,B];pf=a.norm(-B,A);unitmaps=[];records=[];status='RUNNING';error=None
    def pullback(P):
     if not P:return a.Z,{'actual_p_degree':-1}
     dp=int(P.degrees()[1]);groups=[coefficient(a,P,1,j)for j in range(dp+1)];hor=a.Z
     for G in reversed(groups):hor=a.add(a.mul(hor,pf),a.poly(G))
     Ap=[a.o];Bp=[a.o]
     for j in range(dp):Ap.append(a.pmul(Ap[-1],A));Bp.append(a.pmul(Bp[-1],-B))
     raw=a.z
     for j,G in enumerate(groups):raw=a.bound(raw+a.pmul(G,a.pmul(Bp[j],Ap[dp-j])))
     assert hor==a.norm(raw,Ap[dp]);a.unit(hor[1]);return hor,{'actual_p_degree':dp,'actual_cleared_image_text':str(raw),'actual_clear_denominator_text':str(Ap[dp])}
    def normal(F):
     before=F;U=a.o
     for z in a.units:
      while F[0]and not F[0].is_constant()and not F[0]%z:F=a.norm(F[0]//z,F[1]);U=a.pmul(U,z)
     assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    try:
     originalunits=list(a.units)
     for z in originalunits:
      F,m=pullback(z);assert F[0],('ACTUAL_AS_UNIT_IMAGE_IDENTICALLY_ZERO',str(z));sc,ff=F[0].factor();back=a.C.constant(sc)
      for f,e in ff:
       for j in range(int(e)):back=a.pmul(back,f)
       f=f/f.leading_coefficient()
       if f not in a.units:a.units.append(f)
      assert back==F[0];unitmaps.append({'actual_old_unit_text':str(z),'actual_p_image_fraction':a.encode(F),'actual_factors':[(str(f),int(e))for f,e in ff]})
     for idx in [1,11,15,2,5,6]:
      F,m=pullback(rows[idx]);F,U=normal(F);P=primitive(a,F[0])if F[0]else F[0];records.append({'source_index':idx,'kind':'actual_P_unit'if idx==15 else'actual_necessary','actual_p_map':m,'actual_fraction':a.encode(F),'actual_removed_AS_unit_text':str(U),'actual_poly_text':str(P)});print('DELTA_OPENZ_LC_ZERO_ROW',idx,P.degrees(),len(P.to_dict()),a.products,a.maxbits,round(time.monotonic()-st,3),flush=True)
     status='SELECTED_ORIGINAL_DELTA_ZERO_OPENZ_FIRST_LC_ZERO_P_RATIONAL_SOURCES_NATIVE_PASS'
    except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'type':type(e).__name__,'message':str(e)}
    finally:
     signal.alarm(0);out={'status':status,'error':error,'scope':'ONLY proper Delta=0,Z nonzero,actual first h2 leading coefficient zero. Coprime univariate A,B and p AS unit force A,B AS units ON this closed locus; p=-B/A. No global LC unit or AS exclusion asserted.','actual_LC_p_linear_factor_text':str(J),'actual_LC_other_known_AS_unit_text':str(other),'actual_A_text':str(A),'actual_B_text':str(B),'actual_A_B_Bezout':[str(embed(al)),str(embed(be))],'actual_p_fraction':a.encode(pf),'actual_unit_maps':unitmaps,'working_unit_texts':list(map(str,a.units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('DELTA_OPENZ_FIRST_LC_ZERO_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

    assert out['error'] is None,out['error']
    return out
