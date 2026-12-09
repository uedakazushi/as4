"""Genuine trace-inverse parent, scaled phase unit, and all-closed z quartic cover.
All substitutions retain the original k and both original r roots.
"""
import signal,time,resource
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_trace_inverse_parent_scaled_phase_special_constant_five_QQ_unit_weights.json.gz'

def cayley_parent_chart(previous258,previous260,previous261):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 def working(names,weights):
  a=arithmetic(names);base=a.bound
  def bound(P):
   P=base(P);assert all(sum(e*w for e,w in zip(m,weights))<=100 for m in P.to_dict()),'GENUINE_CAYLEY_MONOMIAL_PHYSICAL_100';return P
  a.bound=bound;return a
 o=working(('a','j','t','v','k'),[2,3,4,2,0]);A,J,T,VO,KO=o.C.gens();b=working(('x','y','z','v','k'),[2,3,2,2,0]);X,Y,Z,V,K=b.C.gens();previous=previous258;assert previous260['closed_j_plus_one_s_plus_r_zero_original_AS_empty'];assert previous261['closed_AJ_plus_two_s_plus_r_squared_zero_original_AS_empty'];old=previous['fresh_five_actual_rational_parent_inverse_phase_equations_early_known_unit_positive_backmaps'];o.units=[o.bound(fmpq_mpoly(s,o.C))for s in old['actual_known_AS_unit_factors']]+[J+1,A*J+2];Q=o.bound(J*J+A*J+1);R=b.bound(1-X*Y*Y)
 forward=[o.norm(A-2,A+2),o.norm(1-J,1+J),o.norm(J*(A+2)*T,Q),o.poly(VO),o.poly(KO)];inverse=[b.norm(2*(1+X),1-X),b.norm(1-Y,1+Y),b.norm(Z*R,1-Y*Y),b.poly(V),b.poly(K)]
 for F in forward:assert o.unit(F[1])
 units=[X,Y,Z,1-X,1+X,1-Y,1+Y,1-X*Y,1+X*Y,R,Z+1,1+X*Z,1+X+2*X*Z,3+X+4*X*Z,1-Y*Y+Z*R,(Z+1)*R-(Y-1)**2,1+3*X,3+X,V,V-1,V+1];units=list(map(b.bound,units));b.units=units
 def sub(P,oa,na,graphs,ix=0):
  if not P:return na.Z
  if ix==len(graphs):assert P.is_constant();return na.poly(na.C.constant(P.leading_coefficient()))
  G=na.Z
  for e in range(max(0,int(P.degrees()[ix])),-1,-1):G=na.add(na.mul(G,graphs[ix]),sub(coefficient(oa,P,ix,e),oa,na,graphs,ix+1))
  return G
 def subfrac(F,oa,na,graphs,checkunit=True):
  N=sub(F[0],oa,na,graphs);D=sub(F[1],oa,na,graphs)
  if checkunit:assert na.unit(D[0])and na.unit(D[1])
  return na.mul(N,na.inv(D))
 unitrecords=[];refs=0
 for i,F in enumerate(units):
  G=sub(F,b,o,forward);nf=o.unit(G[0]);df=o.unit(G[1]);refs+=sum(len(P.to_dict())for P in G);unitrecords.append({'actual_new_unit_index':i,'actual_new_unit':str(F),'actual_old_parent_fraction':o.encode(G),'actual_old_numerator_known_unit_factorization':nf,'actual_old_denominator_known_unit_factorization':df})
 for F in inverse:assert b.unit(F[1])
 twoway=[]
 for i,F in enumerate(forward):
  G=subfrac(F,o,b,inverse);target=b.poly(b.C.gens()[i]);assert not b.sub(G,target)[0];twoway.append({'direction':'old_definition_to_new','actual_coordinate_index':i,'actual_fraction':b.encode(G)});refs+=sum(len(P.to_dict())for P in G)
 for i,F in enumerate(inverse):
  G=subfrac(F,b,o,forward);target=o.poly(o.C.gens()[i]);assert not o.sub(G,target)[0];twoway.append({'direction':'new_inverse_to_old','actual_coordinate_index':i,'actual_fraction':o.encode(G)});refs+=sum(len(P.to_dict())for P in G)
 oldunitrecords=[]
 for i,F in enumerate(o.units):
  G=sub(F,o,b,inverse);nf=b.unit(G[0]);df=b.unit(G[1]);refs+=sum(len(P.to_dict())for P in G);oldunitrecords.append({'actual_old_unit_index':i,'actual_old_unit':str(F),'actual_new_parent_fraction':b.encode(G),'actual_new_numerator_known_unit_factorization':nf,'actual_new_denominator_known_unit_factorization':df})
 # Small genuine original-coordinate graphs justify physical weights 2,3,2.
 c=make_closed();a=c.a;n,s,r,l,k=a.C.gens()
 for F in[s+r,s+r*r,r*r+r+1,r*r-r+1]:
  a.units.append(a.bound(F));c.actual_parent_monic_factors.append(a.bound(F/F.leading_coefficient()))
 M=a.bound(n*r-r*r-r-1);og=[a.norm(r*r+1,r),a.norm(-(s-r*r),r*(s-1)),a.norm(-s*M,(s-1)*(s-r*r)),a.poly(a.z),a.poly(k)]
 explicit=[a.norm((r-1)**2,(r+1)**2),a.norm((s-r)*(r+1),(s+r)*(r-1)),a.norm(M,(r-1)**2)];original=[]
 for i,F in enumerate(forward[:3]):
  N=sub(F[0],o,a,og);D=sub(F[1],o,a,og);assert c.unit(D[0])and c.unit(D[1]);G=a.mul(N,a.inv(D));assert not a.sub(G,explicit[i])[0]
  for Qq in explicit[i]:assert c.unit(Qq)
  original.append({'actual_coordinate_index':i,'actual_original_explicit_fraction':a.encode(explicit[i]),'actual_positive_original_composition':a.encode(G)});refs+=sum(len(P.to_dict())for P in G+explicit[i])
 # Both actual r roots are retained: compare all three quadratic coefficients.
 rcover=[];scale=o.norm(4*o.o,A+2)
 for i,(F,G)in enumerate(zip([b.poly(1-X),b.poly(-2*(1+X)),b.poly(1-X)],[o.O,o.poly(-A),o.O])):
  back=subfrac(F,b,o,forward);target=o.mul(scale,G);assert not o.sub(back,target)[0];rcover.append({'actual_r_power':i,'actual_new_coefficient':b.encode(F),'actual_old_positive_backmap':o.encode(back)})
 sn=[b.norm((1-X)*(1-Y)**2,4*R),b.norm(2*(1-X)*(1-Y)*(1+Y),4*R),b.norm((1-X)*(1+Y)**2,4*R)];so=[o.norm(J*J,Q),o.norm(2*J,Q),o.norm(o.o,Q)];srecords=[]
 for i,(F,G)in enumerate(zip(sn,so)):
  back=subfrac(F,b,o,forward);assert not o.sub(back,G)[0];srecords.append({'actual_r_power':i,'actual_new_s_coefficient':b.encode(F),'actual_old_positive_backmap':o.encode(back)})
 nn=b.norm(3+X+4*X*Z,1-X);no=o.add(o.poly(A+1),o.norm(J*(A*A-4)*T,Q));assert not o.sub(subfrac(nn,b,o,forward),no)[0]
 phase=refs+sum(len(P.to_dict())for P in units+o.units)+sum(sum(len(P.to_dict())for P in F)for F in forward+inverse+sn+so+[nn,no]);assert phase<=100000
 out=finish(b,st,{'status':'GENUINE_CAYLEY_PARENT_X_Y_Z_TWO_WAY_ORIGINAL_R_DOUBLE_COVER_ALL_KNOWN_UNIT_POSITIVE_GRAPHS_NATIVE_PASS_WIP','actual_new_names':['x','y','z','v','k'],'actual_original_physical_weights':[2,3,2,2,0],'actual_new_unit_factors':list(map(str,units)),'actual_forward_old_parent_fractions':[o.encode(F)for F in forward],'actual_inverse_new_parent_fractions':[b.encode(F)for F in inverse],'actual_all_new_unit_positive_old_backmaps':unitrecords,'actual_all_old_unit_positive_new_backmaps':oldunitrecords,'actual_all_two_way_coordinate_graphs':twoway,'actual_original_x_y_z_positive_graphs':original,'actual_original_r_quadratic_two_root_cover_coefficient_backmaps':rcover,'actual_original_s_quadratic_in_r_positive_backmaps':srecords,'actual_n_fraction':b.encode(nn),'actual_reference_terms':refs,'actual_full_phase_terms':phase,'actual_old_parent_native_products':o.products,'actual_old_parent_native_maxbits':o.maxbits,'actual_original_parent_native_products':a.products,'actual_original_parent_native_maxbits':a.maxbits})

 return out

def cayley_five_sources(previous258,chart):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2));O=fmpq_mpoly_ctx.get(('a','j','t','v','k'));old=previous258['fresh_five_actual_rational_parent_inverse_phase_equations_early_known_unit_positive_backmaps'];P=[fmpq_mpoly(s,O)for s in old['actual_five_primitive_rational_parent_phase_polynomials']];a=arithmetic(('x','y','z','v','k'));X,Y,Z,V,K=a.C.gens();base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+2*m[2]+2*m[3]<=100 for m in P.to_dict()),'GENUINE_CAYLEY_PHYSICAL_100';return P
 a.bound=bound;R=bound(1-X*Y*Y);U=[bound(fmpq_mpoly(s,a.C))for s in chart['actual_new_unit_factors']];a.units=U;cache={};refs=0;records=[];outputs=[];whole=sum(len(F.to_dict())for F in P)
 def power(F,e):
  lab=str(F),e
  if lab not in cache:
   ret=a.o;B=F;ee=e
   while ee:
    if ee&1:ret=a.pmul(ret,B)
    ee//=2
    if ee:B=a.pmul(B,B)
   cache[lab]=bound(ret)
  return cache[lab]
 for i,F in enumerate(P):
  mm=F.to_dict();ee=max(int(m[0])for m in mm);ff=max(0,max(int(m[2]-m[1])for m in mm));gg=max(int(m[1]+m[2])for m in mm);G=a.z;maxphys=0
  for mo,q in mm.items():
   ea,ej,et,ev,ek=map(int,mo);exps=[ea,ee-ea,ff+ej-et,gg-ej-et,et,et,ev,ek];assert min(exps)>=0;phy=2*ee+3*(ff+gg)+4*et+2*ev;assert phy<=100;maxphys=max(maxphys,phy);term=bound(a.C.constant(q*2**ea))
   for B,e in zip([1+X,1-X,1-Y,1+Y,Z,R,V,K],exps):
    if e:term=a.pmul(term,power(B,e))
   G=bound(G+term)
  before=G;removed=a.o;factors=[]
  for j,B in enumerate(U):
   while G and not G.is_constant():
    Q,rem=divmod(G,B);bound(Q);bound(rem)
    if rem:break
    product=a.pmul(Q,B);refs+=len(product.to_dict());assert product==G;G=Q;removed=a.pmul(removed,B);factors.append(j)
  assert a.unit(removed);check=a.pmul(G,removed);refs+=len(check.to_dict());assert check==before;D=a.pmul(a.pmul(power(1-X,ee),power(1-Y,ff)),power(1+Y,gg));assert a.unit(D)
  outputs.append(G);records.append({'actual_old_phase_source_index':i,'actual_denominator_powers_one_minus_x_one_minus_y_one_plus_y':[ee,ff,gg],'actual_known_unit_denominator':str(D),'actual_raw_full_cleared_phase_polynomial':str(before),'actual_removed_known_AS_unit':str(removed),'actual_removed_unit_indices':factors,'actual_primitive_Cayley_phase_polynomial':str(G),'actual_maximum_raw_monomial_product_physical_upper':maxphys,'actual_per_term_positive_graph_identity':'a=2(1+x)/(1-x), j=(1-y)/(1+y), t=z*(1-x*y^2)/((1-y)*(1+y)); exponent vector ea,E-ea,F+ej-et,G-ej-et,et,et,ev,ek is nonnegative and checked for every original monomial before any product; no oversized polynomial is divided into chunks'});whole+=sum(len(H.to_dict())for H in[G,before,removed,D]);print('GENUINE_CAYLEY_PHASE_SOURCE',i,'OLD',len(F.to_dict()),'NEW',len(G.to_dict()),'DEGREES',G.degrees(),'RAW_PHYS',maxphys,'REMOVED',str(removed),'REFS',refs,time.monotonic()-st,flush=True)
  phase=refs+whole+sum(len(H.to_dict())for H in cache.values())+sum(len(H.to_dict())for H in U);assert phase<=100000,'ENTIRE_FIVE_SOURCE_CACHE_REFERENCE_INPUT_OUTPUT_PHASE_100000'
 out=finish(a,st,{'status':'GENUINE_CAYLEY_PARENT_FIVE_ACTUAL_PHASE_POLYNOMIALS_FULL_POSITIVE_EARLY_KNOWN_UNIT_SOURCE_NATIVE_PASS_WIP','actual_five_primitive_Cayley_phase_polynomials':list(map(str,outputs)),'actual_known_Cayley_AS_unit_factors':list(map(str,U)),'actual_full_positive_source_transformation_records':records,'actual_reference_terms':refs,'actual_source_input_cache_output_terms':whole+sum(len(H.to_dict())for H in cache.values()),'actual_full_phase_terms':phase})

 return out

def scaled_phase_five_sources(source):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 def working(names,weights):
  a=arithmetic(names);base=a.bound
  def bound(F):
   F=base(F);assert all(sum(int(e)*w for e,w in zip(m,weights))<=100 for m in F.to_dict()),'GENUINE_SCALED_PHASE_PHYSICAL_100';return F
  a.bound=bound;return a
 o=working(('x','y','z','v','k'),[2,3,2,2,0]);Xo,Yo,Zo,Vo,Ko=o.C.gens();a=working(('x','y','z','p','k'),[2,3,2,5,0]);X,Y,Z,P,K=a.C.gens();src=source;oldP=[o.bound(fmpq_mpoly(s,o.C))for s in src['actual_five_primitive_Cayley_phase_polynomials']];oldU=[o.bound(fmpq_mpoly(s,o.C))for s in src['actual_known_Cayley_AS_unit_factors']];o.units=oldU;Ro=o.bound(1-Xo*Yo*Yo);R=a.bound(1-X*Y*Y);L1=a.bound((1+Y)*P-R);L2=a.bound((1+Y)*P-2*R)
 def cv(F):return a.bound(a.C.from_dict({tuple(map(int,m)):q for m,q in F.to_dict().items()}))
 units=[cv(F)for F in oldU[:18]]+[P,L1,L2];a.units=units;forward=o.norm(Ro*(Vo+1),1+Yo);inverse=a.norm((1+Y)*P-R,R);assert o.unit(forward[0])and o.unit(forward[1]);assert a.unit(inverse[1]);assert o.norm(o.pmul(1+Yo,forward[0])-o.pmul(Ro,forward[1]),o.pmul(Ro,forward[1]))==o.poly(Vo)
 phase_unit_backmaps=[]
 for name,back,expected in [('L1',o.sub(o.mul(o.poly(1+Yo),forward),o.poly(Ro)),o.poly(o.bound(Ro*Vo))),('L2',o.sub(o.mul(o.poly(1+Yo),forward),o.poly(2*Ro)),o.poly(o.bound(Ro*(Vo-1))))]:
  assert not o.sub(back,expected)[0];nf=o.unit(back[0]);df=o.unit(back[1]);phase_unit_backmaps.append({'actual_new_phase_unit':name,'actual_positive_old_phase_fraction':o.encode(back),'actual_old_numerator_unit_factorization':nf,'actual_old_denominator_unit_factorization':df})
 phase_back=a.mul(a.norm(R,1+Y),a.add(inverse,a.O));assert not a.sub(phase_back,a.poly(P))[0]
 # Fresh original-parent-plus-actual-v graph gives conservative phase weight5.
 g=working(('n','s','r','v','k'),[0,2,1,2,0]);n,s,r,v,k=g.C.gens();xg=g.norm((r-1)**2,(r+1)**2);yg=g.norm((s-r)*(r+1),(s+r)*(r-1));rg=g.sub(g.O,g.mul(xg,g.mul(yg,yg)));pg=g.mul(g.mul(rg,g.poly(v+1)),g.inv(g.add(g.O,yg)));pexp=g.norm(2*s*(r-1)*(v+1),(s+r)*(s-1));assert not g.sub(pg,pexp)[0]
 for H in pexp:g.bound(H);assert max((2*m[1]+m[2]+2*m[3]for m in H.to_dict()),default=0)<=5
 records=[];outputs=[];refs=0;inp=sum(len(F.to_dict())for F in oldP+oldU);cache=0
 for i,F in enumerate(oldP):
  cc=[coefficient(o,F,3,e)for e in range(3)];AA=o.bound(cc[0]-cc[1]+cc[2]);BB=o.bound(cc[1]-2*cc[2]);CC=cc[2];abar,rem=divmod(AA,Ro);o.bound(abar);assert not rem;cbar,rem=divmod(CC,o.pmul(Ro,Ro));o.bound(cbar);assert not rem;assert o.pmul(abar,Ro)==AA;assert o.pmul(cbar,o.pmul(Ro,Ro))==CC
  A1,B1,C1=map(cv,[abar,BB,cbar]);R2=a.pmul(R,R);pp=a.pmul(P,P);Y2=a.pmul(1+Y,1+Y);t0=a.pmul(A1,R2);t1=a.pmul(B1,a.pmul(1+Y,P));t2=a.pmul(C1,a.pmul(R,a.pmul(Y2,pp)));raw=a.bound(t0+t1+t2);refs+=sum(len(Q.to_dict())for Q in[t0,t1,t2]);cache+=sum(len(Q.to_dict())for Q in[A1,B1,C1,R2,pp,Y2]);G=raw;removed=a.o;factors=[]
  for j,U in enumerate(units):
   while G and not G.is_constant():
    Q,rem=divmod(G,U);a.bound(Q);a.bound(rem)
    if rem:break
    check=a.pmul(Q,U);refs+=len(check.to_dict());assert check==G;G=Q;removed=a.pmul(removed,U);factors.append(j)
  assert a.unit(removed);check=a.pmul(G,removed);refs+=len(check.to_dict());assert check==raw;outputs.append(G);records.append({'actual_original_Cayley_phase_index':i,'actual_shifted_phase_constant_R_quotient':str(A1),'actual_shifted_phase_linear_coefficient':str(B1),'actual_shifted_phase_quadratic_R2_quotient':str(C1),'actual_full_three_cleared_products':list(map(str,[t0,t1,t2])),'actual_raw_cleared_phase_polynomial':str(raw),'actual_removed_known_AS_unit':str(removed),'actual_removed_unit_indices':factors,'actual_new_primitive_phase_polynomial':str(G),'actual_positive_graph_identity':'R*F(v=(1+y)*p/R-1)=removed*G, since F(v=w-1)=R*Abar+B*w+R^2*Cbar*w^2. All three full native products checked; R and removed are actual ASunits.'});print('SCALED_GENUINE_PHASE_SOURCE',i,'TERMS',len(G.to_dict()),'DEGREES',G.degrees(),'PHYS',int(max(2*m[0]+3*m[1]+2*m[2]+5*m[3]for m in G.to_dict())),'REMOVED',str(removed),time.monotonic()-st,flush=True)
 phase=refs+inp+cache+sum(len(F.to_dict())for F in outputs+units)+sum(len(fmpq_mpoly(r['actual_raw_cleared_phase_polynomial'],a.C).to_dict())for r in records);assert phase<=100000
 out=finish(a,st,{'status':'GENUINE_CAYLEY_PARENT_SCALED_ACTUAL_INVERSE_PHASE_POSITIVE_CHART_AND_ALL_FIVE_SOURCE_NATIVE_PASS_WIP','actual_names':['x','y','z','p','k'],'actual_physical_weights':[2,3,2,5,0],'actual_forward_phase_fraction':o.encode(forward),'actual_inverse_phase_fraction':a.encode(inverse),'actual_original_n_s_r_v_phase_fraction':g.encode(pexp),'actual_five_primitive_scaled_phase_polynomials':list(map(str,outputs)),'actual_known_scaled_phase_AS_unit_factors':list(map(str,units)),'actual_all_five_positive_source_backmaps':records,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'actual_old_phase_native_products':o.products,'actual_original_phase_native_products':g.products})
 out['actual_phase_unit_positive_backmaps']=phase_unit_backmaps
 out['actual_new_to_old_to_new_phase_composition']=a.encode(phase_back)
 out['actual_full_phase_terms']+=sum(len(r['actual_positive_old_phase_fraction']['real'])+len(r['actual_positive_old_phase_fraction']['den'])for r in phase_unit_backmaps)+sum(len(g.to_dict())for g in phase_back)
 assert out['actual_full_phase_terms']<=100000
 return out

def trace_inverse_u_five_sources(source):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 def working(names,ww):
  a=arithmetic(names);base=a.bound
  def bound(F):
   F=base(F);assert all(sum(int(e)*w for e,w in zip(m,ww))<=100 for m in F.to_dict()),'GENUINE_TRACE_INVERSE_U_PHYSICAL_100';return F
  a.bound=bound;return a
 o=working(('x','y','z','p','k'),[2,3,2,5,0]);Xo,Yo,Zo,Po,Ko=o.C.gens();a=working(('u','y','z','p','k'),[4,3,2,5,0]);U,Y,Z,P,K=a.C.gens();src=source;F=[o.bound(fmpq_mpoly(t,o.C))for t in src['actual_five_primitive_scaled_phase_polynomials']];OU=[o.bound(fmpq_mpoly(t,o.C))for t in src['actual_known_scaled_phase_AS_unit_factors']];o.units=OU;forward=o.poly(o.bound(1-Xo*Yo*Yo));inverse=a.norm(1-U,Y*Y);assert o.unit(forward[0]);cache={};refs=0
 def power(B,e):
  lab=str(B),e
  if lab not in cache:
   C=a.o;G=B;d=e
   while d:
    if d&1:C=a.pmul(C,G)
    d//=2
    if d:G=a.pmul(G,G)
   cache[lab]=a.bound(C)
  return cache[lab]
 def transform(F):
  N=max(0,max(2*int(m[0])-int(m[1])for m in F.to_dict()));G=a.z;maxphy=0
  for m,c in F.to_dict().items():
   ex,ey,ez,ep,ek=map(int,m);ey2=N+ey-2*ex;assert ey2>=0;phy=4*ex+3*ey2+2*ez+5*ep;assert phy<=100;maxphy=max(maxphy,phy);q=a.bound(a.C.constant(c))
   for B,e in[(1-U,ex),(Y,ey2),(Z,ez),(P,ep),(K,ek)]:
    if e:q=a.pmul(q,power(B,e))
   G=a.bound(G+q)
  return G,N,maxphy
 units=[];urecs=[]
 for i,V in enumerate(OU):
  W,N,maxphy=transform(V);assert W;units.append(W);urecs.append({'actual_old_unit_index':i,'actual_old_unit':str(V),'actual_y_denominator_power':N,'actual_cleared_new_unit':str(W),'actual_maximum_raw_product_physical_upper':maxphy})
 def back_small(F):
  G=o.z
  for m,c in F.to_dict().items():
   eu,ey,ez,ep,ek=map(int,m);H=o.C.constant(c)
   for B,e in[(forward[0],eu),(Yo,ey),(Zo,ez),(Po,ep),(Ko,ek)]:
    if e:H=o.pmul(H,o.bound(B**e))
   G=o.bound(G+H)
  return G
 unit_backchecks=[]
 for i,(W,rec)in enumerate(zip(units,urecs)):
  back=back_small(W);expected=o.pmul(Yo**rec['actual_y_denominator_power'],OU[i]);assert back==expected;refs+=len(back.to_dict())+len(expected.to_dict());unit_backchecks.append({'actual_new_unit_index':i,'actual_full_old_parent_backmap':str(back),'actual_old_unit_positive_y_multiple':str(expected)})
 xback=o.norm(1-forward[0],Yo*Yo);assert not o.sub(xback,o.poly(Xo))[0]
 uback=a.sub(a.O,a.mul(inverse,a.poly(Y*Y)));assert not a.sub(uback,a.poly(U))[0]
 a.units=units;assert a.unit(Y)and a.unit(U)and a.unit(1-U);assert a.unit(inverse[1])
 # All original variables and original k remain genuine; u has original weight4.
 g=working(('n','s','r','v','k'),[0,2,1,2,0]);n,s,r,v,k=g.C.gens();xg=g.norm((r-1)**2,(r+1)**2);yg=g.norm((s-r)*(r+1),(s+r)*(r-1));ug=g.sub(g.O,g.mul(xg,g.mul(yg,yg)));uexp=g.norm(4*s*r,(s+r)**2);assert not g.sub(ug,uexp)[0]
 for B in uexp:assert max((2*m[1]+m[2]+2*m[3]for m in B.to_dict()),default=0)<=4
 outputs=[];records=[];whole=sum(len(B.to_dict())for B in F+OU)
 for i,V in enumerate(F):
  W,N,maxphy=transform(V);raw=W;removed=a.o;indices=[]
  for j,B in enumerate(units):
   while W and not W.is_constant():
    Q,rem=divmod(W,B);a.bound(Q);a.bound(rem)
    if rem:break
    check=a.pmul(Q,B);refs+=len(check.to_dict());assert check==W;W=Q;removed=a.pmul(removed,B);indices.append(j)
  assert a.unit(removed);check=a.pmul(removed,W);refs+=len(check.to_dict());assert check==raw;outputs.append(W);records.append({'actual_old_source_index':i,'actual_y_denominator_power':N,'actual_raw_cleared_polynomial':str(raw),'actual_removed_known_AS_unit':str(removed),'actual_removed_unit_indices':indices,'actual_primitive_u_parent_phase_source':str(W),'actual_maximum_raw_product_physical_upper':maxphy,'actual_per_term_positive_graph_identity':'x=(1-u)/y^2; y^N*F((1-u)/y^2,y,z,p,k)=removed*G. Every old monomial ex,ey,ez,ep,ek maps to nonnegative exponent profile (1-u)^ex*y^(N+ey-2ex)*z^ez*p^ep*k^ek before any product; no k alias or over-cap chunking.'});whole+=sum(len(B.to_dict())for B in[raw,removed,W]);print('GENUINE_U_PARENT_PHASE_SOURCE',i,'TERMS',len(W.to_dict()),'DEGREES',W.degrees(),'CLEAR_Y',N,'RAW_PHY',maxphy,'PHYS',int(max(4*m[0]+3*m[1]+2*m[2]+5*m[3]for m in W.to_dict())),'REMOVED',str(removed),time.monotonic()-st,flush=True)
 phase=refs+whole+sum(len(B.to_dict())for B in cache.values())+sum(len(B.to_dict())for B in units);assert phase<=100000
 out=finish(a,st,{'status':'GENUINE_TRUE_TRACE_INVERSE_U_PARENT_ALL_FIVE_SCALED_PHASE_SOURCES_NATIVE_PASS_WIP','actual_names':['u','y','z','p','k'],'actual_physical_weights':[4,3,2,5,0],'actual_forward_u_fraction':o.encode(forward),'actual_inverse_x_fraction':a.encode(inverse),'actual_original_u_fraction':g.encode(uexp),'actual_all_unit_positive_transformations':urecs,'actual_five_primitive_u_parent_phase_polynomials':list(map(str,outputs)),'actual_known_u_parent_AS_unit_factors':list(map(str,units)),'actual_all_positive_phase_source_transformations':records,'actual_reference_terms':refs,'actual_full_phase_terms':phase,'actual_original_native_products':g.products})
 out['actual_full_two_way_parent_unit_backmaps']=unit_backchecks
 out['actual_full_two_way_u_parent_compositions']=[o.encode(xback),a.encode(uback)]
 out['actual_old_parent_unit_backmap_native_products']=o.products
 out['actual_full_phase_terms']+=sum(len(g.to_dict())for g in xback+uback)
 assert out['actual_full_phase_terms']<=100000
 return out

def closed_special_phase_sources(source):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2));a=arithmetic(('u','y','z','p','k'));X,Y,Z,P,K=a.C.gens();base=a.bound
 def bound(F):
  F=base(F);assert all(4*m[0]+3*m[1]+2*m[2]+5*m[3]<=100 for m in F.to_dict());return F
 a.bound=bound;f=K*K+2*K-1;cp=bound(-4-2*K);src=source;F=[bound(fmpq_mpoly(t,a.C))for t in src['actual_five_primitive_u_parent_phase_polynomials']];U=[bound(fmpq_mpoly(t,a.C))for t in src['actual_known_u_parent_AS_unit_factors']];refs=0
 def red(G):
  q,r=divmod(bound(G),f);bound(q);bound(r);assert a.pmul(q,f)+r==G;return r,q
 R=bound(1-X*Y*Y);unitparent=bound((1-X)*X**4);numscale=bound(fmpq(274877906944,5)*(12*K-5));lc=coefficient(a,F[4],2,4);whole=a.pmul(a.pmul(a.pmul(numscale,unitparent),P),P+4+2*K);lcgot,lcq=red(whole);assert lcgot==lc
 scale0=fmpq(274877906944,5);scale_conjugate=bound(scale0*(-29-12*K));scale_inverse=bound((-29-12*K)/scale0)
 assert red(a.pmul(numscale,scale_conjugate))[0]==a.C.constant(scale0*scale0)
 assert not red(a.pmul(numscale,scale_inverse)-a.o)[0]
 cpconj=bound(-4-2*(-2-K));assert red(a.pmul(cp,cpconj))[0]==-4*a.o
 def sub(F):
  nonlocal refs
  d=int(F.degrees()[3]);raw=a.z
  for e in range(d,-1,-1):raw=bound(a.pmul(raw,cp)+coefficient(a,F,3,e))
  G,Qf=red(raw);Q,rem=divmod(F-raw,P-cp);bound(Q);assert not rem;product=a.pmul(P-cp,Q);corr=a.pmul(Qf,f);assert F==bound(G+product+corr);refs+=len(product.to_dict())+len(corr.to_dict());return G,{'actual_specialized_polynomial':str(G),'actual_full_unreduced_substitution':str(raw),'actual_phase_boundary_correction':str(Q),'actual_k_minpoly_correction':str(Qf),'actual_full_phase_boundary_product':str(product),'actual_full_k_correction_product':str(corr)}
 units=[];urecs=[];records=[];outputs=[]
 for i,G in enumerate(U):
  V,rec=sub(G);assert V;units.append(V);rec['actual_original_unit_index']=i;urecs.append(rec)
 for i,G in enumerate(F):
  V,rec=sub(G);before=V;removed=a.o;indices=[]
  for j,W in enumerate(units):
   if all(not m[0]and not m[1]and not m[2]and not m[3]for m in W.to_dict()):continue
   while V:
    Q,rem=divmod(V,W);bound(Q);bound(rem)
    if rem:break
    V=bound(Q);removed=a.pmul(removed,W);indices.append(j)
  assert a.pmul(removed,V)==before;outputs.append(V);rec.update(actual_original_source_index=i,actual_removed_closed_unit_indices=indices,actual_removed_known_closed_AS_unit=str(removed),actual_primitive_closed_phase_source=str(V));records.append(rec);print('SPECIAL_SCALED_PHASE_CONSTANT_CLOSED_SOURCE',i,len(V.to_dict()),V.degrees(),'PHYS',int(max((4*m[0]+3*m[1]+2*m[2]for m in V.to_dict()),default=0)),time.monotonic()-st,flush=True)
 phase=refs+sum(len(G.to_dict())for G in F+U+units+outputs+[whole,lc,unitparent,numscale,lcq])+sum(len(fmpq_mpoly(rec['actual_phase_boundary_correction'],a.C).to_dict())for rec in records+urecs);assert phase<=100000
 out=finish(a,st,{'status':'GENUINE_SCALED_PHASE_P_PLUS_4_PLUS_2K_CLOSED_SOURCES_AND_Z4_LEADING_UNIT_FACTOR_NATIVE_PASS_WIP','actual_constant_phase':str(cp),'actual_closed_phase_equation':str(P-cp),'actual_z4_source_leading_coefficient':str(lc),'actual_known_parent_unit_part':str(unitparent),'actual_numeric_K_unit_scale':str(numscale),'actual_full_unreduced_leading_factor_product':str(whole),'actual_leading_k_minpoly_correction':str(lcq),'actual_five_primitive_closed_constant_phase_polynomials':list(map(str,outputs)),'actual_known_closed_constant_phase_AS_units':list(map(str,units)),'actual_unit_specialization_backmaps':urecs,'actual_source_specialization_backmaps':records,'actual_reference_terms':refs,'actual_full_phase_terms':phase})
 out['actual_numeric_K_scale_nonzero_norm']=str(scale0*scale0)
 out['actual_numeric_K_scale_inverse']=str(scale_inverse)
 out['actual_full_phase_terms']+=len(scale_inverse.to_dict())+len(scale_conjugate.to_dict())
 assert out['actual_full_phase_terms']<=100000
 return out

def closed_special_phase_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('u','y','z','p','k'));U,Y,Z,P,K=a.C.gens();base=a.bound
 def bound(F):
  F=base(F);assert all(4*m[0]+3*m[1]+2*m[2]+5*m[3]<=100 for m in F.to_dict());return F
 a.bound=bound;F=[bound(fmpq_mpoly(t,a.C))for t in source['actual_five_primitive_closed_constant_phase_polynomials']];units=[bound(fmpq_mpoly(t,a.C))for t in source['actual_known_closed_constant_phase_AS_units']];assert len(fixed['actual_unit_factor_powers'])==len(units);W=[bound(fmpq_mpoly(t,a.C))for t in fixed['actual_literal_five_QQ_weights']];assert len(W)==len(F)==5;D=a.o;refs=0
 for G,e in zip(units,fixed['actual_unit_factor_powers']):
  assert isinstance(e,int)and 0<=e<=100
  for _ in range(e):D=a.pmul(D,G);refs+=len(D.to_dict())
 assert str(D)==fixed['actual_known_AS_unit_target'];full=a.z;inp=sum(len(G.to_dict())for G in F+W+units+[D])
 for G,w in zip(F,W):
  H=a.pmul(G,w);refs+=len(H.to_dict());full=bound(full+H);assert refs+inp<=100000
 f=K*K+2*K-1;q,r=divmod(full-D,f);bound(q);assert not r,'literal special phase unit identity failed';corr=a.pmul(q,f);refs+=len(corr.to_dict());assert full==bound(D+corr);phase=refs+inp+sum(len(G.to_dict())for G in[full,q,corr]);assert phase<=100000
 _,changed=divmod(bound(full+F[0]-D),f);assert changed==F[0]and changed
 return finish(a,st,{'actual_five_closed_sources':list(map(str,F)),'actual_literal_five_QQ_weights':list(map(str,W)),'actual_unit_factor_powers':fixed['actual_unit_factor_powers'],'actual_known_closed_AS_unit_target':str(D),'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(q),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_full_phase_terms':phase,'actual_changed_literal_weight_rejected':True,'closed_actual_scaled_phase_p_plus_4_plus_2k_zero_original_AS_empty':True,'p_plus_4_plus_2k_actual_unit_on_entire_current_H0_AS_domain':True,'logical_bridge':'Every source vanishes on the entire genuine p=-4-2k closed AS part, and each target factor is the fresh image of an adopted actual ASunit. The literal full original-k2 identity excludes all such points. Only after this exclusion p+4+2k is added as an actual phase unit. Its conjugate Norm is never inverted.'})

def global_quartic_cover(source,closed,unit):
 st=time.monotonic();signal.alarm(120);assert unit['closed_actual_scaled_phase_p_plus_4_plus_2k_zero_original_AS_empty'];a=arithmetic(('u','y','z','p','k'));U,Y,Z,P,K=a.C.gens();base=a.bound
 def bound(F):
  F=base(F);assert all(4*m[0]+3*m[1]+2*m[2]+5*m[3]<=100 for m in F.to_dict());return F
 a.bound=bound;F=bound(fmpq_mpoly(source['actual_five_primitive_u_parent_phase_polynomials'][4],a.C));cc=[coefficient(a,F,2,e)for e in range(5)];lc=cc[4];assert str(lc)==closed['actual_z4_source_leading_coefficient'];assert not any(m[2]for m in lc.to_dict());full=a.z;refs=0
 for e,G in enumerate(cc):H=a.pmul(G,Z**e);refs+=len(H.to_dict());full=bound(full+H)
 assert full==F;fractions=[a.norm(G,lc)for G in cc];assert fractions[4]==a.O
 parentden=bound(Y*Y-1+U);nn=bound(3*Y*Y+(1-U)*(1+4*Z));slope=a.norm(4*(1-U),parentden);nzero=a.norm(3*Y*Y+1-U,parentden);a.units=[bound(fmpq_mpoly(t,a.C))for t in source['actual_known_u_parent_AS_unit_factors']];assert a.unit(slope[0])and a.unit(slope[1]);assert a.norm(nn,parentden)==a.add(nzero,a.mul(slope,a.poly(Z)))
 phase=refs+sum(len(G.to_dict())for G in cc+[F,lc,parentden,nn])+sum(len(G.to_dict())for H in fractions+[slope,nzero]for G in H);assert phase<=100000
 return finish(a,st,{'actual_global_original_necessary_quartic_source':str(F),'actual_quartic_coefficients':list(map(str,cc)),'actual_leading_coefficient':str(lc),'actual_monic_coefficient_fractions':[a.encode(H)for H in fractions],'actual_n_fraction':a.encode(a.norm(nn,parentden)),'actual_n_affine_z_slope_known_unit':a.encode(slope),'actual_n_affine_z_constant':a.encode(nzero),'actual_full_phase_terms':phase,'global_actual_necessary_monic_z_quartic_ambient_cover_before_z_dependent_unit_gates':True,'all_closed_fixed_actual_u_parent_y_scaled_phase_k_z_fibre_length_at_most_four':True,'all_closed_fixed_actual_original_r_s_scaled_phase_k_n_candidates_at_most_four':True,'no_Norm_of_z_dependent_AS_unit_is_inverted':True,'whole_H0_AS_empty_or_global_parent_finite_not_proved':True,'logical_bridge':'The z4 coefficient equals nonzero numeric K scale*(1-u)*u^4*p*(p+4+2k), modulo original f. All parent/phase factors are actual units, the last only after the fresh closed-phase exclusion. Divide by this actual denominator literally, without its conjugate Norm. This gives a monic quartic ambient cover over the z-independent base. Leave z-dependent n/eta/N1/N2 gates as open conditions, never invert their four-branch Norm. Every closed fibre of the necessary chart is a localization/quotient of the degree4 finite algebra and has length<=4. n is affine in z with checked actual unit slope. This proves neither global finite parent nor all H0 ASempty.'})
