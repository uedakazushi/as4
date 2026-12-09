"""Global physical nonzero nil-pairing phase, all original Q and actual P."""
import functools,itertools,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import archive
INPUT='research_inputs/first_I_diagonal_global_physical_beta_unit_original15Q_P_square_linear_affine_three_phase_expected_rows.json.gz'
QD='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'

def polynomial_source(previous):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[u,u-1,u+1,u*u+1,A,k-1,k+1];old=previous['fresh_global_full_original_free_four_source_and_left_inverse'];src=previous['fresh_original_actual_regular_frame_C_source_and_full_parent_M'];B=[[a.decode(v)for v in row]for row in old['actual_global_original_twelve_phase_four_source']];L=[[a.decode(v)for v in row]for row in old['actual_global_original_kernel_left_inverse']];P=[[a.z]*4 for i in range(12)];scales=[];LP=[]
 for j in range(4):
  D=a.o
  for i in range(12):de=B[i][j][1];D=a.pmul(D//D.gcd(de),de)
  a.unit(D);V=[a.pmul(B[i][j][0],D//B[i][j][1])for i in range(12)];G=a.z
  for v in V:G=G.gcd(v)
  a.unit(G);scale=a.norm(D,G);a.unit(scale[0]);a.unit(scale[1]);scales.append(a.encode(scale))
  for i in range(12):P[i][j]=a.bound(V[i]//G);assert a.poly(P[i][j])==a.mul(scale,B[i][j])
  LP.append([a.mul(v,a.inv(scale))for v in L[j]])
 def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 PP=[[a.poly(v)for v in row]for row in P];assert mm(LP,PP)==[[a.O if i==j else a.Z for j in range(4)]for i in range(4)];M=[[a.decode(v)for v in row]for row in previous['fresh_six_known_unit_pivots_and_full_row_column_identity']['actual_original_M']];assert not any(v[0]for row in mm(M,PP)for v in row);T=[[a.decode(v)for v in row]for row in src['original_phase_from_actual_C_phase']];Cb=[[[a.decode(v)for v in row]for row in cb]for cb in src['actual_C_basis']];raw=mm(T,PP);CSS=[[[a.total(a.mul(cb[i][j],PP[h][q])for h,cb in enumerate(Cb)if cb[i][j][0]and PP[h][q][0])for q in range(4)]for j in range(6)]for i in range(6)]
 def normalize(rows):
  D=a.o
  for row in rows:
   for v in row:D=a.pmul(D//D.gcd(v[1]),v[1])
  a.unit(D);polys=[[a.pmul(v[0],D//v[1])for v in row]for row in rows];G=a.z
  for row in polys:
   for P in row:G=G.gcd(P)
  a.unit(G);out=[[a.bound(P//G)for P in row]for row in polys];scale=a.norm(D,G);a.unit(scale[0]);a.unit(scale[1])
  for row,orig in zip(out,rows):
   for P,V in zip(row,orig):assert a.poly(P)==a.mul(scale,V)
  return out,a.encode(scale)
 rn,rs=normalize(raw);cn,cs=normalize([row for rr in CSS for row in rr]);cn=[cn[i*6:i*6+6]for i in range(6)]
 return finish(a,st,{'actual_polynomial_global_four_source':[[str(v)for v in row]for row in P],'actual_known_unit_column_scales':scales,'actual_scaled_global_left_inverse':[[a.encode(v)for v in row]for row in LP],'actual_original_raw_twelve_phase_polynomial_map':[[str(v)for v in row]for row in rn],'actual_symmetric_six_CSS_four_phase_polynomial_coefficients':[[[str(v)for v in row]for row in rr]for rr in cn],'actual_raw_phase_global_unit_multiplier':rs,'actual_main_P_frame_global_unit_multiplier':cs,'all_original_M_kernel_left_inverse_raw_phase_CSS_maps_backchecked':True})

def original_physical_beta(cyclic):
 st=time.monotonic();signal.alarm(120);K=Field(*sp.symbols('n u'));n,u=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');t=u+1/u
 def dec(co):
  def p(row):return sum((K(fmpq(q))*n**int(m[0])*t**int(m[1])for m,q in row),z)
  return(p(co['real'])+ii*p(co['imag']))/p(co['den'])
 F=[[dec(v)for v in row]for row in cyclic['actual_original_F']];B=[[dec(v)for v in row]for row in cyclic['actual_original_twelve_C_source']];v=[z,o,-1/u,z];zz=[z,o,-u,z];aa=[o,z,z,z]
 def frame(X,Y):return[sum((X[i]*Y[j]*F[4*i+j][h]for i,j in itertools.product(range(4),repeat=2)if X[i]and Y[j]and F[4*i+j][h]),z)for h in range(12)]
 assert not any(frame(v,v));X=frame(v,zz);Y=frame(v,aa);pairs=list(itertools.combinations(range(12),2));beta=[sum(((X[i]*Y[j]-X[j]*Y[i])*B[q][h]for q,(i,j)in enumerate(pairs)if(X[i]and Y[j])or(X[j]and Y[i])),z)for h in range(12)];factor=(o-ii)*(u*u-1)**2/(4*u**3);expected=[z]*12;expected[0]=o;expected[4]=2*u;expected[7]=2*o;assert beta==[factor*v for v in expected];assert all(not v.imag for v in expected);assert time.monotonic()-st<120;signal.alarm(0)
 # Complement determinant in the actual original dual generators, fully cleared.
 a=arithmetic(('u','A','C'));au,A,C=a.C.gens();H=[[a.z,au,-a.o,a.z],[a.z,a.o,-au,a.z],[A,a.z,C,a.o],[a.o,a.z,a.z,a.z]];det=a.z
 for pp in itertools.permutations(range(4)):
  term=a.C.constant((-1)**sum(pp[i]>pp[j]for i in range(4)for j in range(i+1,4)))
  for i in range(4):term=a.pmul(term,H[i][pp[i]])
  det=a.bound(det+term)
 assert det==au*au-1
 return {'actual_original_beta_word':'w(v_plus,v_minus,v_plus,a)','actual_original_beta_twelve_coefficients':list(map(encode,beta)),'actual_original_beta_global_nonzero_prefactor':encode(factor),'actual_original_beta_raw_phase_linear_form':'v0+2*u*v4+2*v7','all12_original_beta_coefficients_exact':True,'actual_cleared_complement_basis_determinant':str(det),'beta_AS_unit_logic':'RetainedASrankBv2andradicalspan(v,e); actualbasis(v,z,e,a)det=u-1/u unit bycleareddeterminant. Its quotientcomplement(z,a)hasalternatingmatrix[0,beta;-beta,0],so beta!=0. Prefactor=(1-i)*(u²-1)²/(4u³)nonzero. Hencev0+2uv4+2v7ASunit. ASpointclaimnotunconditionalunitonalllinearMsolutions.','native_products':K.multiplications,'native_max_degrees':K.max_degrees,'complement_native_products':a.products,'complement_native_max_degrees':a.maxdegrees,'complement_native_max_bits':a.maxbits}

def beta_phase_map(source,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[u,u-1,u+1,u*u+1,A,k-1,k+1];rn=[[a.bound(fmpq_mpoly(v,a.C))for v in row]for row in source['actual_original_raw_twelve_phase_polynomial_map']];CSS=[[[a.bound(fmpq_mpoly(v,a.C))for v in row]for row in rr]for rr in source['actual_symmetric_six_CSS_four_phase_polynomial_coefficients']];beta=[a.bound(rn[0][j]+a.pmul(2*u,rn[4][j])+2*rn[7][j])for j in range(4)];G=a.z
 for P in beta:G=G.gcd(P)
 a.unit(G);assert str(G)==fixed['expected_global_beta_parameter_unit_content'];primitive=[a.bound(P//G)for P in beta];assert list(map(str,primitive))==fixed['expected_primitive_global_beta_linear_coefficients'];aa=a.bound((n*n-n+2*u*u)/2)
 def forward(rows):
  out=[]
  for row in rows:
   new=[a.bound(row[0]+a.pmul(aa,row[3])),a.bound(row[1]+row[3]),a.bound(row[2]+a.pmul(n-1,row[3])),row[3]];back=[a.bound(new[0]-a.pmul(aa,new[3])),a.bound(new[1]-new[3]),a.bound(new[2]-a.pmul(n-1,new[3])),new[3]];assert back==row;out.append(new)
  return out
 R=forward(rn);CC=forward([row for rr in CSS for row in rr]);CC=[CC[i*6:i*6+6]for i in range(6)];newbeta=[a.bound(R[0][j]+a.pmul(2*u,R[4][j])+2*R[7][j])for j in range(4)];assert newbeta==[a.z,a.z,a.z,2*G]
 return finish(a,st,{'actual_beta_original_four_linear_coefficients':list(map(str,beta)),'actual_removed_global_known_beta_content':str(G),'actual_primitive_beta_linear_coefficients':list(map(str,primitive)),'actual_physical_phase_b':'b=z3-z1-(n-1)*z2-(n²-n+2u²)*z0/2','actual_inverse_global_phase_change':'z3=b+x1+(n-1)*x2+(n²-n+2u²)*x0/2,z0=x0,z1=x1,z2=x2','actual_original_raw_twelve_phase_map_in_x0_x1_x2_b':[[str(v)for v in row]for row in R],'actual_CSS_four_phase_coefficients_in_x0_x1_x2_b':[[[str(v)for v in row]for row in rr]for rr in CC],'all_raw_and_CSS_phase_changes_two_way_exact':True,'actual_raw_beta_after_phase_change_coefficients':list(map(str,newbeta)),'b_is_AS_unit_on_entire_current_AS_domain':True})

def all_original_fifteen_Q(phase,fixed):
 whole=time.monotonic();a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[u,u-1,u+1,u*u+1,A,k-1,k+1,n,n-1,n+1,n-3];rn=[[a.bound(fmpq_mpoly(v,a.C))for v in row]for row in phase['actual_original_raw_twelve_phase_map_in_x0_x1_x2_b']];mons=[tuple(int(i==j)for i in range(4))for j in range(4)];forms=[{m:v for m,v in zip(mons,row)if v}for row in rn];qd=archive(QD);qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']];assert len(texts)==15
 def pmul(P,Q):
  out={}
  for mo,v in P.items():
   for mm,w in Q.items():loc=tuple(int(x+y)for x,y in zip(mo,mm));out[loc]=a.bound(out.get(loc,a.z)+a.pmul(v,w))
  assert sum(len(v.to_dict())for v in out.values())<=100000;return{m:v for m,v in out.items()if v}
 @functools.cache
 def product(i,j):return pmul(forms[i],forms[j])
 records=[]
 for idx,text in enumerate(texts):
  st=time.monotonic();signal.alarm(120);data=fmpq_mpoly(text,qc).to_dict();power=max(int(m[14])for m in data);out={}
  for m,co in data.items():
   i,j=[j for j,e in enumerate(m[:12])for zz in range(int(e))];param=a.bound(a.C.constant(co)*n**int(m[12]+m[13])*(u*u+1)**int(m[14])*u**(power-int(m[14])))
   for mo,P in product(min(i,j),max(i,j)).items():out[mo]=a.bound(out.get(mo,a.z)+a.pmul(param,P))
  out={m:v for m,v in out.items()if v};assert sum(len(v.to_dict())for v in out.values())<=100000;original={m:v for m,v in out.items()};U=a.o
  if out:
   for un in a.units:
    while all(not P%un for P in out.values()):out={m:a.bound(P//un)for m,P in out.items()};U=a.pmul(U,un)
   for m,P in out.items():assert a.pmul(P,U)==original[m]
   a.unit(U)
  encoded=[[list(m),str(P)]for m,P in sorted(out.items())];assert encoded==fixed['expected_all15_Q_in_x0_x1_x2_b'][str(idx)];assert all(m[2]<=1 for m in out)
  records.append(finish(a,st,{'owner':idx,'actual_literal_original_Q':text,'actual_clear_u_power_for_t_substitution':power,'actual_only_known_AS_unit_content_removed':str(U),'actual_x0_x1_x2_b_quadric':encoded,'all_original_coefficients_reconstructed':True,'x2_degree_at_most_one':True}));assert time.monotonic()-whole<600
 anchor=next(r for r in records if r['owner']==10);co={tuple(m):fmpq_mpoly(t,a.C)for m,t in anchor['actual_x0_x1_x2_b_quadric']}[(1,0,1,0)];assert co==a.bound(-16*A**3*(u*u-1)**3*(u*u+1)**2*(k*k-1));a.unit(co)
 return {'all15_literal_original_Q_in_physical_unit_phase':records,'actual_anchor_original_Q_owner':10,'actual_anchor_x0_x2_AS_unit_coefficient':str(co),'actual_all_phase2_monomials':list(map(list,sorted({tuple(m)for r in records for m,t in r['actual_x0_x1_x2_b_quadric']}))),'all15_Q_have_x2_degree_at_most_one':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'each_literal_original_Q_stage_below120s':True}

def actual_main_P(phase,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[u,u-1,u+1,u*u+1,A,k-1,k+1];CSS=[[[a.bound(fmpq_mpoly(v,a.C))for v in row]for row in rr]for rr in phase['actual_CSS_four_phase_coefficients_in_x0_x1_x2_b']];contents=[];normalized=[[[a.z]*4 for j in range(6)]for i in range(6)]
 for h in range(4):
  G=a.z
  for i in range(6):
   for j in range(i+1,6):G=G.gcd(CSS[i][j][h])
  a.unit(G);contents.append(G)
  for i in range(6):
   for j in range(6):normalized[i][j][h]=a.bound(CSS[i][j][h]//G);assert a.pmul(normalized[i][j][h],G)==CSS[i][j][h]
 mons=[tuple(int(i==j)for i in range(4))for j in range(4)];CC=[[{m:v for m,v in zip(mons,row)if v}for row in rr]for rr in normalized]
 def add(P,Q,sign=1):
  R=dict(P)
  for m,v in Q.items():R[m]=a.bound(R.get(m,a.z)+sign*v)
  R={m:v for m,v in R.items()if v};assert sum(len(v.to_dict())for v in R.values())<=100000;return R
 def pmul(P,Q):
  R={}
  for m,v in P.items():
   for mm,w in Q.items():loc=tuple(int(x+y)for x,y in zip(m,mm));R[loc]=a.bound(R.get(loc,a.z)+a.pmul(v,w))
  R={m:v for m,v in R.items()if v};assert sum(len(v.to_dict())for v in R.values())<=100000;return R
 @functools.cache
 def pf(ix):
  if not ix:return{(0,0,0,0):a.o}
  R={}
  for j in range(1,len(ix)):R=add(R,pmul(CC[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),(-1)**(j+1))
  return R
 PN=pf(tuple(range(6)));P={}
 for mo,V in PN.items():
  for h,degree in enumerate(mo):
   for zz in range(int(degree)):V=a.pmul(V,contents[h])
  P[mo]=V
 assert sum(len(v.to_dict())for v in P.values())<=100000;assert all(m[3]>=2 for m in P);gamma=[]
 for h in range(4):mo=tuple(int(j==h)+(2 if j==3 else 0)for j in range(4));gamma.append(P.get(mo,a.z))
 G=a.z
 for V in gamma:G=G.gcd(V)
 a.unit(G);assert str(G)==fixed['expected_P_beta_square_known_parameter_unit_content'];primitive=[a.bound(V//G)for V in gamma];assert list(map(str,primitive))==fixed['expected_P_beta_square_primitive_linear_unit_coefficients']
 for h,V in enumerate(gamma):assert a.pmul(G,primitive[h])==V
 f=a.bound(fmpq_mpoly(fixed['actual_qplus_minpoly_text'],a.C));closed=[];division=[]
 for V in primitive:
  Q,R=divmod(V,f);assert a.bound(a.pmul(Q,f)+R)==V;closed.append(R);division.append(str(Q))
 assert not any(closed[:3])and str(closed[3])==fixed['expected_qplus_closed_gamma3_text'];L=a.bound(u*A+u*c+1);J=a.bound(n*n*u*A+n*u*u*A*c-2*n*u*A+n*u*c+u*u*A*A-u*u*A*c+u*u*c*c-u*A-u*c+1);expected=a.bound(2*k*A*A*(u*u-1)**3);expected=a.pmul(a.pmul(expected,L),J);assert closed[3]==expected;assert a.bound(k*(k+2))==a.bound(f+a.o)
 return finish(a,st,{'actual_CSS_phase_column_known_unit_contents':list(map(str,contents)),'actual_normalized_main_P_coefficients':[[list(m),str(v)]for m,v in sorted(PN.items())],'actual_full_main_P_coefficients':[[list(m),str(v)]for m,v in sorted(P.items())],'actual_main_P_equals_b_squared_times_known_unit_times_linear':True,'actual_removed_known_global_P_content':str(G),'actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b':list(map(str,primitive)),'gamma_is_AS_unit_after_beta_phase_normalization':True,'actual_qplus_minpoly':str(f),'actual_full_gamma_division_by_qplus_quotients':division,'actual_qplus_closed_gamma_coefficients':list(map(str,closed)),'actual_qplus_closed_new_parameter_AS_unit_L':str(L),'actual_qplus_closed_new_parameter_AS_unit_J':str(J),'all_conjugate_qplus_closed_actual_gamma3_factorization_exact':True,'qplus_closed_parameter_L_J_are_AS_units_ONLY_ON_THIS_CLOSED_BRANCH':True,'logical_bridge':'CSSsourceisactualoriginalmainPframewithknownunitoverallscale. Eachphasecolumncontentunitfactoredandfullyrestored, recursivePf fullphasepolynomialnative; onlyfourtermsremain, P=G*b²*gamma, Gglobalknownunit. OriginalAS Punitandbunit=>gammaunitALLcurrentAS. Onqplus=k²+2k-1zero, exactQQdivisiongivesgamma0/1/2zero andgamma3=2kA²(u²-1)³LJ. k(k+2)=qplus+1 givesclosedkunit; b/G/Punits=>L,JunitONclosedbranch. No globalL/Jorqplusunitassumed.'})
