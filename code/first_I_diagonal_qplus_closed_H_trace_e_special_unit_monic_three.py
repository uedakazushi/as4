"""Genuine w=theta*z, all-closed e=8+2k exclusion, and monic cubic cover.
Original k is unchanged; only checked numeric Q(k) constants use Norm inverses.
"""
import signal,time,resource
from flint import fmpq,fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish

INPUT='research_inputs/first_I_diagonal_qplus_closed_H_trace_e_8_plus_2k_closed_five_literal_QQ_unit_weights.json.gz'

def working(names,weights):
 a=arithmetic(names);base=a.bound
 def bound(F):
  F=base(F)
  assert all(sum(int(e)*w for e,w in zip(m,weights))<=100 for m in F.to_dict()),'GENUINE_W_ORIGINAL_PHYSICAL_100'
  return F
 a.bound=bound
 return a

def stage():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 return st

def reduce_k(a,F):
 k=a.C.gens()[4];f=a.bound(k*k+2*k-1);Q,R=divmod(a.bound(F),f);a.bound(Q);a.bound(R)
 assert F==a.bound(a.pmul(Q,f)+R)
 return R,Q

def genuine_w_chart_and_five_sources(previous262):
 st=stage();old=previous262['fresh_genuine_true_trace_inverse_parent_positive_unit_graphs_and_all_five_sources']
 assert previous262['p_plus_4_plus_2k_actual_unit_on_entire_current_H0_AS_domain']
 o=working(('u','y','z','p','k'),[4,3,2,5,0]);Uo,Yo,Zo,Po,Ko=o.C.gens()
 a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens()
 F=[o.bound(fmpq_mpoly(t,o.C))for t in old['actual_five_primitive_u_parent_phase_polynomials']]
 OU=[o.bound(fmpq_mpoly(t,o.C))for t in old['actual_known_u_parent_AS_unit_factors']]+[o.bound(Po+4+2*Ko)]
 o.units=OU;assert o.unit(Uo)and o.unit(Zo)
 refs=0;cache={}
 def back(G):
  nonlocal refs
  out=o.z
  for m,q in G.to_dict().items():
   eu,ey,ew,ep,ek=map(int,m);H=o.bound(o.C.constant(q))
   for B,e in [(Uo,eu),(Yo,ey),(o.pmul(Uo,Zo),ew),(Po,ep),(Ko,ek)]:
    if e:
     key=str(B),e
     if key not in cache:cache[key]=o.bound(B**e)
     H=o.pmul(H,cache[key])
   out=o.bound(out+H)
  refs+=len(out.to_dict())
  return out
 def transform(G,source=False):
  h=max(0,-min(int(m[0]-m[2])for m in G.to_dict()))
  if source:assert h==0,'ALL_FIVE_ACTUAL_U_EXPONENTS_DOMINATE_Z_EXPONENTS'
  data={}
  for m,q in G.to_dict().items():
   eu,ey,ez,ep,ek=map(int,m);ex=(eu-ez+h,ey,ez,ep,ek);assert min(ex)>=0
   assert 4*ex[0]+3*ey+6*ez+5*ep<=100
   data[ex]=q
  H=a.bound(a.C.from_dict(data));got=back(H);expected=o.pmul(o.bound(Uo**h),G);assert got==expected
  return H,h,got,expected
 units=[];urecs=[]
 for i,G in enumerate(OU):
  H,h,got,expected=transform(G);units.append(H)
  urecs.append({'actual_old_unit_index':i,'actual_old_unit':str(G),'actual_u_denominator_power':h,'actual_new_unit_numerator':str(H),'actual_full_original_coordinate_backmap':str(got),'actual_positive_original_unit_multiple':str(expected)})
 a.units=units;assert a.unit(U)and a.unit(W)
 outputs=[];recs=[]
 for i,G in enumerate(F):
  H,h,got,expected=transform(G,True);outputs.append(H)
  recs.append({'actual_source_index':i,'actual_new_w_polynomial':str(H),'actual_full_old_positive_backmap':str(got),'actual_source_identity':'Fw(u,y,u*z,p,k)=Fz(u,y,z,p,k), checked with full native monomial products. Every exponent eu-ez is nonnegative before construction.'})
 inverse=a.norm(W,U);assert a.unit(inverse[1]);assert a.mul(a.poly(U),inverse)==a.poly(W)
 # Small original-coordinate graph independently checks the conservative weight six.
 g=working(('n','s','r','v','k'),[0,2,1,2,0]);n,s,r,v,k=g.C.gens();M=g.bound(n*r-r*r-r-1)
 ug=g.norm(4*s*r,(s+r)**2);zg=g.norm(M,(r-1)**2);wg=g.mul(ug,zg);explicit=g.norm(4*s*r*M,(s+r)**2*(r-1)**2)
 assert not g.sub(wg,explicit)[0]
 for B in explicit:assert max((2*m[1]+m[2]+2*m[3]for m in B.to_dict()),default=0)<=6
 phase=refs+sum(len(G.to_dict())for G in F+OU+units+outputs)+sum(len(G.to_dict())for G in cache.values())+sum(len(G.to_dict())for G in wg+explicit+inverse)
 assert phase<=100000
 return finish(a,st,{'actual_names':['u','y','w','p','k'],'actual_original_physical_weights':[4,3,6,5,0],'actual_genuine_coordinate_graph':'w=u*z=4*s*r*(n*r-r^2-r-1)/((s+r)^2*(r-1)^2)','actual_inverse_z_fraction':a.encode(inverse),'actual_original_w_fraction':g.encode(explicit),'actual_five_w_phase_polynomials':list(map(str,outputs)),'actual_known_w_AS_unit_numerators':list(map(str,units)),'actual_unit_positive_original_backmaps':urecs,'actual_five_source_positive_original_backmaps':recs,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'actual_old_coordinate_native_products':o.products,'actual_old_coordinate_native_maxbits':o.maxbits,'actual_original_graph_native_products':g.products,'actual_original_r_double_cover':'The entire adopted262 two-root r cover is reused. No r-root, n-root or k-conjugate is selected.'})

def closed_special_trace_sources(source):
 st=stage();a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens();f=K*K+2*K-1
 F=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_five_w_phase_polynomials']]
 units=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_known_w_AS_unit_numerators']]
 c=a.bound((3-K)/7);cbar=a.bound((5+K)/7)
 assert reduce_k(a,a.pmul(c,cbar))[0]==a.C.constant(fmpq(2,7))
 assert reduce_k(a,a.pmul(c-1,cbar-1))[0]==a.C.constant(fmpq(1,7))
 scale=a.bound(fmpq(2**28,7)*(4-9*K));scale_conj=a.bound(fmpq(2**28,7)*(22+9*K));scale_inv=a.bound((22+9*K)/2**28)
 assert reduce_k(a,a.pmul(scale,scale_conj))[0]==a.C.constant(fmpq(2**56,7))
 assert reduce_k(a,a.pmul(scale,scale_inv))[0]==a.o
 B=a.bound(7*U+K-3);lp=a.bound(P+4+2*K);lc=coefficient(a,F[1],2,3)
 product=a.pmul(a.pmul(a.pmul(scale,B),P),lp);got,q=reduce_k(a,product);assert got==lc
 refs=len(product.to_dict());records=[];urecs=[];outputs=[];closedunits=[]
 def sub(G):
  nonlocal refs
  raw=a.z
  for e in range(max(0,int(G.degrees()[0])),-1,-1):raw=a.bound(a.pmul(raw,c)+coefficient(a,G,0,e))
  H,Qf=reduce_k(a,raw);Q,rem=divmod(G-raw,U-c);a.bound(Q);assert not rem
  boundary=a.pmul(U-c,Q);corr=a.pmul(Qf,f);assert G==a.bound(H+boundary+corr)
  refs+=len(boundary.to_dict())+len(corr.to_dict())
  return H,{'actual_specialized_polynomial':str(H),'actual_full_raw_k_substitution':str(raw),'actual_parent_boundary_correction':str(Q),'actual_k_minpoly_correction':str(Qf),'actual_full_parent_boundary_product':str(boundary),'actual_full_k_correction_product':str(corr)}
 for i,G in enumerate(units):
  H,rec=sub(G);assert H;closedunits.append(H);rec['actual_original_unit_index']=i;urecs.append(rec)
 for i,G in enumerate(F):
  H,rec=sub(G);qscale=H.leading_coefficient();assert qscale;normalized=a.bound(H/qscale);assert a.pmul(a.C.constant(qscale),normalized)==H
  outputs.append(normalized);rec.update(actual_source_index=i,actual_nonzero_QQ_normalization=str(qscale),actual_normalized_closed_source=str(normalized));records.append(rec)
  print('CLOSED_TRUE_TRACE_E_SPECIAL_SOURCE',i,len(normalized.to_dict()),normalized.degrees(),time.monotonic()-st,flush=True)
 assert int(outputs[1].degrees()[2])==2
 phase=refs+sum(len(G.to_dict())for G in F+units+outputs+closedunits+[c,cbar,scale,scale_conj,scale_inv,B,lp,lc,product,q])
 phase+=sum(len(fmpq_mpoly(r[key],a.C).to_dict())for r in records+urecs for key in ['actual_parent_boundary_correction','actual_k_minpoly_correction','actual_full_raw_k_substitution'])
 assert phase<=100000
 return finish(a,st,{'actual_special_parent_value':str(c),'actual_closed_parent_equation':str(U-c),'actual_c_numeric_nonzero_norm':'2/7','actual_c_minus_one_numeric_nonzero_norm':'1/7','actual_cubic_w_source_index':1,'actual_cubic_w_leading_coefficient':str(lc),'actual_numeric_K_scale':str(scale),'actual_numeric_K_scale_nonzero_norm':str(fmpq(2**56,7)),'actual_numeric_K_scale_inverse':str(scale_inv),'actual_global_parent_factor':str(B),'actual_global_phase_unit_factor':str(lp),'actual_full_unreduced_leading_factor_product':str(product),'actual_leading_k_correction':str(q),'actual_five_closed_sources':list(map(str,outputs)),'actual_known_closed_AS_units':list(map(str,closedunits)),'actual_source_positive_specialization_backmaps':records,'actual_unit_positive_specialization_backmaps':urecs,'actual_reference_terms':refs,'actual_full_phase_terms':phase})

def closed_special_trace_unit(source,fixed):
 st=stage();a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens()
 F=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_five_closed_sources']]
 units=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_known_closed_AS_units']]
 weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_literal_five_QQ_weights']];powers=fixed['actual_unit_factor_powers']
 assert len(weights)==len(F)==5 and len(powers)==len(units)
 D=a.o;refs=0
 for G,e in zip(units,powers):
  assert isinstance(e,int)and 0<=e<=100
  for _ in range(e):D=a.pmul(D,G);refs+=len(D.to_dict())
 assert str(D)==fixed['actual_known_AS_unit_target']
 full=a.z;inp=sum(len(G.to_dict())for G in F+weights+units+[D])
 for G,w in zip(F,weights):
  H=a.pmul(G,w);refs+=len(H.to_dict());full=a.bound(full+H);assert refs+inp<=100000
 reduced,Q=reduce_k(a,full-D);assert not reduced,'CLOSED_TRUE_TRACE_SPECIAL_LITERAL_QQ_UNIT_IDENTITY'
 corr=a.pmul(Q,K*K+2*K-1);refs+=len(corr.to_dict());assert full==a.bound(D+corr)
 changed,_=reduce_k(a,a.bound(full+F[0]-D));assert changed==F[0]and changed
 phase=refs+inp+sum(len(G.to_dict())for G in [full,Q,corr]);assert phase<=100000
 return finish(a,st,{'actual_five_closed_sources':list(map(str,F)),'actual_literal_five_QQ_weights':list(map(str,weights)),'actual_unit_factor_powers':powers,'actual_known_AS_unit_target':str(D),'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(Q),'actual_changed_weight_rejected':True,'closed_actual_u_equals_3_minus_k_over_7_original_AS_empty':True,'actual_7u_plus_k_minus_3_unit_on_entire_H0_AS_domain':True,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'All five sources vanish on every actual u=(3-k)/7 AS point. Every factor of the target is a fresh positive image of an adopted actual ASunit. The full literal QQ identity with original k and its f correction excludes the entire closed part, in every characteristic-zero k embedding. Only then is 7u+k-3 added as an actual parent unit. Its unknown parent/conjugate Norm is never inverted.'})

def global_monic_cubic_cover(source,closed,unit):
 st=stage();assert unit['closed_actual_u_equals_3_minus_k_over_7_original_AS_empty']
 a=working(('u','y','w','p','k'),[4,3,6,5,0]);U,Y,W,P,K=a.C.gens()
 F=a.bound(fmpq_mpoly(source['actual_five_w_phase_polynomials'][1],a.C));cc=[coefficient(a,F,2,e)for e in range(4)];lc=cc[3]
 assert str(lc)==closed['actual_cubic_w_leading_coefficient']and not any(m[2]for m in lc.to_dict())
 full=a.z;refs=0
 for e,G in enumerate(cc):H=a.pmul(G,W**e);refs+=len(H.to_dict());full=a.bound(full+H)
 assert full==F;monic=[a.norm(G,lc)for G in cc];assert monic[3]==a.O
 a.units=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_known_w_AS_unit_numerators']]
 B=a.bound(7*U+K-3);a.units.append(B);d=a.bound(Y*Y-1+U)
 slope=a.norm(4*(1-U),a.pmul(U,d));intercept=a.norm(3*Y*Y+1-U,d)
 assert a.unit(slope[0])and a.unit(slope[1])
 nn=a.norm(a.bound(3*U*Y*Y+(1-U)*(U+4*W)),a.pmul(U,d))
 assert nn==a.add(intercept,a.mul(slope,a.poly(W)))
 e=a.norm(4-2*U,U);egate=a.sub(e,a.poly(8+2*K));beta=a.bound(-(10+2*K)/7)
 gatefull=a.pmul(beta,B);gate,_=reduce_k(a,gatefull);assert gate==a.bound(4-(10+2*K)*U)
 betabar=a.bound(-(6-2*K)/7);assert reduce_k(a,a.pmul(beta,betabar))[0]==a.C.constant(fmpq(8,7))
 assert not reduce_k(a,a.bound(a.pmul(egate[0],U)-a.pmul(gate,egate[1])))[0]
 phase=refs+sum(len(G.to_dict())for G in cc+[F,lc,d,B,beta,gatefull,gate,betabar])+sum(len(G.to_dict())for H in monic+[slope,intercept,nn,e,egate]for G in H);assert phase<=100000
 return finish(a,st,{'actual_cubic_source_index':1,'actual_cubic_w_source':str(F),'actual_cubic_coefficients_low_to_high':list(map(str,cc)),'actual_actual_unit_leading_denominator':str(lc),'actual_literal_monic_cubic_coefficient_fractions':[a.encode(H)for H in monic],'actual_n_affine_w_intercept':a.encode(intercept),'actual_n_affine_w_unit_slope':a.encode(slope),'actual_n_fraction':a.encode(nn),'actual_true_J_trace_e_fraction':a.encode(e),'actual_new_true_trace_e_minus_8_minus_2k_fraction':a.encode(egate),'actual_positive_trace_gate_scalar':str(beta),'actual_numeric_trace_scalar_nonzero_norm':'8/7','actual_full_unreduced_trace_gate_product':str(gatefull),'actual_global_parent_AS_unit':str(B),'actual_true_trace_e_minus_8_minus_2k_global_AS_unit':True,'all_closed_fixed_u_y_p_k_ambient_necessary_w_fibre_length_at_most_three':True,'all_closed_fixed_original_r_s_p_k_n_geometric_candidates_at_most_three':True,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'logical_bridge':'The literal cubic leading coefficient is a nonzero numeric Q(k) unit times the actual units (7u+k-3),p,(p+4+2k), independent of w. Invert it literally to obtain a monic cubic ambient necessary cover. All w-dependent ASunit gates, including n/eta/N1/N2, remain open conditions; none of their three-branch Norms is inverted. A quotient/localization of each closed degree-three fibre has length at most three. The affine n slope is an actual unit. This does not assert the ASopen map itself is globally finite, does not improve the p-unfixed old n/phase six bound, and does not prove whole H0 ASempty/whole parent finiteness/ASsufficiency/isomorphisms/fullAS4.'})
