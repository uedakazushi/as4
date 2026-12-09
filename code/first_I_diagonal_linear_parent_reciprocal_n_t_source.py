"""Exact reciprocal descent of the full general-n rational parent to QQ(i)(n,t).

Use xi2=t2-4,u=(t+xi)/2;all odd parts of actualC and seven basis vanish.
Split original3L exactly and certify the mainP frame factor is a unit.
Native100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n t'));n,t=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');Delta=t*t-4;P0=(z,z);P1=(o,z)
 def add(p,q):return(p[0]+q[0],p[1]+q[1])
 def mul(p,q):return(p[0]*q[0]+p[1]*q[1]*Delta,p[0]*q[1]+p[1]*q[0])
 def scale(p,c):return(p[0]*c,p[1]*c)
 def inv(p):
  norm=p[0]*p[0]-p[1]*p[1]*Delta;assert norm;return(p[0]/norm,-p[1]/norm)
 def div(p,q):return mul(p,inv(q))
 powers=[P1]
 for _ in range(32):powers.append(mul(powers[-1],(t/2,o/2)))
 def evaluate(c):
  def pol(row):
   out=P0
   for m,v in row:
    assert len(m)>=2 and not any(m[2:]);degree=int(m[1]);out=add(out,scale(powers[degree],K(v)*n**int(m[0])))
   return out
  return div(add(pol(c['real']),scale(pol(c['imag']),ii)),pol(c['den']))
 g=archive('certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz');old=archive('certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz')['inherited_global_regular_linear_position_kernel7']['actual_kernel'];generic=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];frame=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source']
 def even(c):
  a,b=evaluate(c);assert not b;return a
 B=[[even(c)for c in row]for row in old['basis']];R=[[K(int(j==a))for j in range(12)]for a in old['free_columns']];Cb=[[[even(c)for c in row]for row in cb]for cb in generic['actual_C_basis']];F=[[even(c)for c in row]for row in frame['actual_descended_frame']];T=[[evaluate(c)for c in row]for row in g['fresh_final_actual_C_to_original_global_phase_unit_change']['actual_global_phase_change']];raw=[[P0 for _ in range(7)]for _ in range(12)]
 for i in range(12):
  for h in range(7):
   for j in range(12):
    if B[j][h]and any(T[i][j]):raw[i][h]=add(raw[i][h],scale(T[i][j],B[j][h]))
 data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def scalar(text):return sum((K(c)*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),z)
 L=[]
 for row in data['linear_rows']:
  out=[P0 for _ in range(7)]
  for j,text in enumerate(row):
   c=scalar(text)
   if c:
    for h in range(7):out[h]=add(out[h],scale(raw[j][h],c))
  L.append(out)
 CC=[[[sum((cb[a][b]*B[j][h]for j,cb in enumerate(Cb)if cb[a][b]and B[j][h]),z)for h in range(7)]for b in range(12)]for a in range(12)];v=[z,t-2,z,o];e=[o,z,-1/(t+2),2*(n-1)/Delta];gv=[sum((((1-ii)*v[a]*e[b]-(1+ii)*e[a]*v[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)if F[4*a+b][j]),z)/ii for j in range(12)];M=[[sum((cb[a][b]*gv[b]for b in range(12)if cb[a][b]and gv[b]),z)for cb in Cb]for a in range(12)];assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(7));assert all(sum((R[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i in range(7)for h in range(7))
 # Reconstruct the original symmetric frame and its actual unit determinant.
 invxi=(z,o/Delta);G=[[P1,P0,invxi,P0],[P0,P1,P0,invxi],[P0,P1,P0,scale(invxi,-o)],[P1,P0,scale(invxi,-o),P0]];PF=[]
 for a,b in itertools.product(range(4),repeat=2):
  row=[]
  for j in range(6):
   out=P0
   for r,s in itertools.product(range(4),repeat=2):
    if F[4*r+s][j]and any(G[a][r])and any(G[b][s]):out=add(out,scale(mul(G[a][r],G[b][s]),F[4*r+s][j]))
   row.append(out)
  PF.append(row)
 Q=[[z]*16 for _ in range(6)]
 for j,(a,b)in enumerate([(0,1),(0,3),(1,3),(2,3)]):Q[j][4*a+b]=Q[j][4*b+a]=o
 Q[4][15]=o;Q[5][5]=o;U=[[P0 for _ in range(6)]for _ in range(6)]
 for i in range(6):
  for j in range(6):
   for a in range(16):
    if Q[i][a]:U[i][j]=add(U[i][j],scale(PF[a][j],Q[i][a]))
 originalF=[[z]*6 for _ in range(16)];specs=[[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
 for j,row in enumerate(specs):
  for a,c in row:originalF[a][j]=c
 for a in range(16):
  for j in range(6):
   value=P0
   for i in range(6):
    if originalF[a][i]:value=add(value,scale(U[i][j],originalF[a][i]))
   assert value==PF[a][j]
 assert all(not(F[4*a+b][j]+F[4*b+a][j])for a,b in itertools.product(range(4),repeat=2)for j in range(6,12))
 AA=[row[:]for row in U];det=P1
 for j in range(6):
  i=next(i for i in range(j,6)if any(AA[i][j]))
  if i!=j:AA[j],AA[i]=AA[i],AA[j];det=scale(det,-o)
  c=AA[j][j];det=mul(det,c);AA[j]=[div(w,c)for w in AA[j]]
  for i in range(j+1,6):
   c=AA[i][j]
   if any(c):AA[i]=[add(w,scale(mul(c,q),-o))for w,q in zip(AA[i],AA[j])]
 norm=mul(det,(det[0],-det[1]));assert not norm[1]and norm[0];factor=lambda pp:[(str(f/f.leading_coefficient()),int(e))for f,e in pp.factor()[1]];nf,df=factor(norm[0].real),factor(norm[0].den);assert not norm[0].imag and{f for f,e in nf+df}<={'t','t - 2','t + 2'}
 assert not det[1]and det[0]==-4*Delta
 anti=[[F[4*a+b][j]for j in range(6,12)]for a,b in itertools.combinations(range(4),2)];antiDet=o
 for j in range(6):
  i=next(i for i in range(j,6)if anti[i][j])
  if i!=j:anti[j],anti[i]=anti[i],anti[j];antiDet=-antiDet
  c=anti[j][j];antiDet*=c;anti[j]=[v/c for v in anti[j]]
  for i in range(j+1,6):
   c=anti[i][j]
   if c:anti[i]=[v-c*w for v,w in zip(anti[i],anti[j])]
 antiNorm=antiDet*antiDet.conjugate();assert antiNorm and not antiNorm.imag
 antiNF,antiDF=factor(antiNorm.real),factor(antiNorm.den);assert{f for f,e in antiNF+antiDF}<={'t','t - 2','t + 2'}
 target_labels=[];targets=[]
 for j,row in enumerate(L):
  for part in range(2):
   line=[c[part]for c in row]
   if any(line):target_labels.append([j,'even'if part==0 else'xi_odd']);targets.append(line)
 D=K.context.constant(1)
 for row in B+[co for rr in CC for co in rr]+targets:
  for c in row:assert not c.imag;D=D*(c.den//D.gcd(c.den))
 poles=factor(D);assert{f for f,e in poles}<={'t','t - 2','t + 2'};poly=lambda p:K(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one));out={'status':'EXACT_GENERAL_N_LINEAR_PARENT_SEVEN_SOURCE_RECIPROCALLY_DESCENDED_TO_T_WITH_ACTUAL_THREEL_EVEN_ODD_TARGETS','parameters':['n','t'],'actual_parent_common_kernel_g_div_i':list(map(encode,gv)),'actual_original_global_phase_even_odd_rows':[[[encode(c)for c in co]for co in row]for row in raw],'actual_descended_frame':[[encode(c)for c in row]for row in F],'actual_basis_B':[[encode(c)for c in row]for row in B],'all_actual_C_basis_and_seven_source_xi_odd_parts_exact_zero':True,'all84_parent_kernel_coefficients_exact_zero':True,'all49_projection_coefficients_exact_identity':True,'actual_original_threeL_even_odd_rows':[[[encode(c)for c in co]for co in row]for row in L],'actual_selected_nonzero_L_target_labels':target_labels,'actual_common_D':encode(poly(D)),'actual_common_D_factors':poles,'actual_cleared_full_C_linear_coefficients':[[[encode(poly(c.real*(D//c.den)))for c in co]for co in rr]for rr in CC],'actual_cleared_L_target_rows':[[encode(poly(c.real*(D//c.den)))for c in row]for row in targets],'actual_original_symmetric_frame_change_det_even_odd':list(map(encode,det)),'actual_symmetric_frame_det_norm_numerator_factors':nf,'actual_symmetric_frame_det_norm_denominator_factors':df,'all96_actual_original_symmetric_frame_identity_coefficients_exact':True,'actual_antisymmetric_frame6minor':encode(antiDet),'actual_antisymmetric_frame_norm_numerator_factors':antiNF,'actual_antisymmetric_frame_norm_denominator_factors':antiDF,'original_mainP_unit_equivalent_to_descended_mainP_unit':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_reciprocal_n_t_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'targets',target_labels,'D',poles,'Pframe_det',[[str(c.raw)for c in det]],'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
