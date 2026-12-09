"""All-closed proper Delta=0,Z=0 exclusion in the actual kappa quartic frame."""
import json,time,signal,resource
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive

def Z_independent_Delta_unit_graphs():
    st=time.monotonic();a=arithmetic(('r','k'));r,k=a.C.gens();t=k*k+1;C=t*t-4;R=t*t+2*t-4;Delta_graph=a.bound(a.pmul(C,r)-R);K=(r-1)*k-t;P3=t**3+4*t*t+2*t-8;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k
    assert a.bound(a.pmul(t,R)-a.pmul(t+2,C))==8*a.o
    assert a.bound(a.pmul(C,K)-a.pmul(k,Delta_graph))==a.pmul(t,2*k-C)
    assert a.bound(a.pmul(C,r+1)-Delta_graph)==2*a.bound(t*t+t-4)
    assert a.bound(a.pmul(A,R)-a.pmul(B,C))==-a.pmul(a.pmul(t,t-2),P3)
    assert a.bound(a.pmul(a.pmul(k-1,k+1),k*k+3))==C
    return {'all_five_actual_Delta_graph_and_K_rplusone_V_unit_identities_exact':True,'scope':'AllproperDelta0,independentofZ. tR-(t+2)C=8=>Cunit,runit=>Runit,rplusoneunit=>t²+t-4unit,globalKunit=>C-2kunit,globalVunit=>P3unit,C=(k-1)(k+1)(k²+3)=>k²+3unit. No Zunit-only scalar or L0-only units used.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def fixed_positive_k4_unit(sources,weights):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('p','k'));p,k=a.C.gens();a.units=[fmpq_mpoly(s,a.C)for s in sources['working_unit_texts']];H=a.decode(sources['actual_monic_Q4_fraction']);target=weights['actual_AS_unit_target_record'];base=target['actual_unit_base'];assert base['kind']=='physical_pure_k_AS_unit_product_power'and base['power']==3 and target['actual_Db_power']==0
    K=a.o;unit_records=[]
    for text in base['actual_pure_k_unit_factors']:
        P=a.bound(fmpq_mpoly(text,a.C));assert all(not m[0]for m in P.to_dict());audit=a.unit(P);K=a.pmul(K,P);unit_records.append({'actual_original_kappa_unit_text':str(P),'actual_workingunit_audit':audit})
    a.unit(K);actual_K3=a.pmul(a.pmul(K,K),K);assert actual_K3.degrees()[1]==96;F=a.poly(actual_K3);steps=[]
    while F[0]and F[0].degrees()[1]>=4:
        before=F;degree=int(F[0].degrees()[1]);w=a.mul(a.norm(coefficient(a,F[0],1,degree),F[1]),a.poly(k**(degree-4)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;pre=F;U=a.o
        for z in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%z:F=a.norm(F[0]//z,F[1]);U=a.pmul(U,z)
        assert a.mul(F,a.poly(U))==pre;a.unit(U);a.unit(F[1]);assert all(not m[1]for m in F[1].to_dict());steps.append({'actual_Q4_weight':a.encode(w),'actual_AS_unit_removed_text':str(U),'actual_new_fraction':a.encode(F)})
    T=primitive(a,F[0]);assert T==fmpq_mpoly(target['actual_target_text'],a.C)and T.degrees()==(40,3)
    order=[{'owner':r['owner'],'true_k_power':r['true_k_power']}for r in sources['records']];assert order==weights['source_order'];P=[a.bound(fmpq_mpoly(r['actual_poly_text'],a.C))for r in sources['records']];W=[a.bound(fmpq_mpoly(s,a.C))for s in weights['actual_positive_weights']];assert len(P)==len(W)==28 and all(all(not m[1]for m in w.to_dict())for w in W)
    result=a.z
    for source,w in zip(P,W):result=a.bound(result+a.pmul(source,w))
    assert result==T;signal.alarm(0);assert time.monotonic()-st<120
    return {'all_closed_proper_Delta_zero_Z_zero_original_AS_empty':True,'actual_physical_kappa_AS_unit_product_text':str(K),'actual_physical_kappa_AS_unit_factor_audits':unit_records,'actual_original_kappa_unit_product_cubed_text':str(actual_K3),'actual_positive_Q4_reduction_of_original_unit_cube':steps,'actual_unit_target_reduced_fraction':a.encode(F),'actual_unit_target_primitive_text':str(T),'actual_source_order':order,'actual_full_original_k4_source_texts':list(map(str,P)),'actual_fixed_positive_univariate_p_weights':list(map(str,W)),'all_full_QQ_fixed_positive_unit_coefficients_exact':True,'logical_bridge':'Each source is an actual214Z0scalarF/G/originalellminor,positivelyreducedbyactualQ4withknownpunitdenominators,thenonlyadoptedASunitcontentsremoved;truekappapowersalsoASnecessary. TargetT is primitive numerator ofthepositiveQ4reduction ofK³,Kproduct12actualkappaASunits valid onALLproperDelta0 independentofZ. ThusTASunit. Fixed28sourceidentitysumWiFi=T contradictsAS;weightsonlyp,allfulloriginalcoefficientschecked. No Q constant/R-2/unknown parameter norm unit assumed.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def original_k4_sources(previous214):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic()
    def timed(s,f):raise TimeoutError('meaningful stage120')
    signal.signal(signal.SIGALRM,timed);signal.alarm(120);a=arithmetic(('p','k'));p,k=a.C.gens();old=arithmetic(('ell','p','k'));x=previous214;t=k*k+1;C=t*t-4;R=t*t+2*t-4;d=(2*p-1)*(p+1);Q=a.bound(d*R-4*p*p);H=a.norm(Q,d)
    graph=arithmetic(('p','c','k'));gp,gc,gk=graph.C.gens();gt=gk*gk+1;gC=gt*gt-4;gR=gt*gt+2*gt-4;gZ=2*gp*gp*gk*gk+2*gp*gc+(gp-1)*gt;gQ=(2*gp-1)*(gp+1)*gR-4*gp*gp;assert graph.bound(2*graph.pmul(gp,graph.bound(graph.pmul(gC,gp)-graph.pmul(gR,gc)))+graph.pmul(gR,gZ))==graph.pmul(gt,gQ)
    a.units=[p,p+1,2*p-1,k,k-1,k+1,t,k*k+3,R,t*t+t-4,k*k-2*k-1,k*k+2*k-1,k**3-k*k+3*k-1,t**3+4*t*t+2*t-8,C-2*k]
    for z in list(a.units):
     sc,ff=z.factor();back=a.C.constant(sc)
     for f,e in ff:
      for j in range(int(e)):back=a.pmul(back,f)
      f=f/f.leading_coefficient()
      if f not in a.units:a.units.append(f)
     assert back==z
    a.unit(d);assert coefficient(a,H[0],1,4)==H[1]
    def project(text):
     P=fmpq_mpoly(text,old.C);assert all(not m[0]for m in P.to_dict());return a.bound(a.C.from_dict({(int(m[1]),int(m[2])):q for m,q in P.to_dict().items()}))
    def normal(F):
     before=F;U=a.o
     for z in a.units:
      while F[0]and not F[0].is_constant()and not F[0]%z:F=a.norm(F[0]//z,F[1]);U=a.pmul(U,z)
     assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    def reduce(F):
     steps=[]
     while F[0]and F[0].degrees()[1]>=4:
      before=F;degree=int(F[0].degrees()[1]);w=a.mul(a.norm(coefficient(a,F[0],1,degree),F[1]),a.poly(k**(degree-4)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;F,U=normal(F);steps.append({'actual_Q4_weight':a.encode(w),'actual_AS_unit_removed_text':str(U),'actual_new_fraction':a.encode(F)})
     F,U=normal(F);return F,U,steps
    data=x['fresh_exact_quadratic_AS_unit_identity_and_local_intersection_weighted_fiber_bound'];sources=[('scalarF',data['actual_F_text']),('scalarG',data['actual_G_text'])]+[(r['actual_original_source_pair'],r['actual_original_parameter_minor_text'])for r in x['fresh_scalar_k30_monic_unit_end_one_parameter_free_envelope_and_five_actual_minor_frames']['actual_five_parameter_minor_sources_and_k29_frames']];records=[];targets=[];status='RUNNING';error=None
    try:
     for owner,text in sources:
      raw=project(text);F,U,steps=reduce(a.poly(raw))
      for kp in range(4):
       G,V,ops=reduce(a.mul(F,a.poly(k**kp)));P=primitive(a,G[0])if G[0]else G[0];records.append({'owner':owner,'true_k_power':kp,'actual_original_scalar_text':str(raw),'actual_initial_Q4_positive_steps':steps if kp==0 else None,'actual_true_k_positive_steps':ops,'actual_fraction':a.encode(G),'actual_unit_removed_text':str(V),'actual_poly_text':str(P)});print('DELTA_Z0_ACTUAL_K4_ROW',owner,kp,P.degrees(),len(P.to_dict()),a.products,a.maxbits,round(time.monotonic()-st,3),flush=True)
     for power in range(13):
      F,U,steps=reduce(a.poly(k**power));P=primitive(a,F[0]);targets.append({'physical_k_unit_power':power,'actual_fraction':a.encode(F),'actual_positive_Q4_steps':steps,'actual_unit_removed_text':str(U),'actual_poly_text':str(P)})
     status='ALL_SELECTED_ORIGINAL_Z0_DELTA_ZERO_KAPPA4_TRUE_K_ACTION_AND_UNIT_K_POWER_TARGETS_NATIVE_PASS_NOT_AS_EXCLUSION'
    except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'type':type(e).__name__,'message':str(e)}
    finally:
     signal.alarm(0);out={'status':status,'error':error,'scope':'ONLY proper Delta=0 AND Z=0 original AS. Q=(2p-1)(p+1)*(kappa4+4kappa2-1)-4p2 necessary by full physical Z/Delta identity. p,p+1,2p-1 ASunits on allZ0 by214; Q k4 LC unit. Q constant and R-2 NOT declared units. Actual kappa retained,all native p/k degrees<=100. No L0-only or Zunit-only units used.','actual_physical_Z_Delta_Q_graph_identity_exact':True,'actual_Q4_text':str(Q),'actual_monic_Q4_fraction':a.encode(H),'working_unit_texts':list(map(str,a.units)),'records':records,'actual_k_unit_power_targets':targets,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('DELTA_Z0_ACTUAL_K4_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

    assert out['error'] is None,out['error']
    return out
