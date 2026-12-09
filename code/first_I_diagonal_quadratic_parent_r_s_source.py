"""Fresh actual two-variable J-quotient source for both quadratic parents.

y2=s, u=(1+y)/(1-y), h=(1+r*y)/(1-r*y).
Keep BOTH y coefficients of the inherited seven basis and global phase T.
Normalize the physical parent by e3, never by the potentially zero e0.
Native100degree/40000bit/100kterms/1mproducts,120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');P0=(z,z);P1=(o,z)
 def add(p,q):return(p[0]+q[0],p[1]+q[1])
 def mul(p,q):return(p[0]*q[0]+s*p[1]*q[1],p[0]*q[1]+p[1]*q[0])
 def scale(p,c):return(p[0]*c,p[1]*c)
 def inv(p):
  norm=p[0]*p[0]-s*p[1]*p[1];assert norm;return(p[0]/norm,-p[1]/norm)
 def div(p,q):return mul(p,inv(q))
 u=((1+s)/(1-s),2/(1-s));h=((1+r*r*s)/(1-r*r*s),2*r/(1-r*r*s));n=(3+r*r*s)/(1-r*r*s);t=2*(1+s)/(1-s);xi=(z,4/(1-s))
 assert add(u,inv(u))==(t,z)
 assert add(h,inv(h))==(n-1,z)
 up=[P1];hp=[P1]
 def power(tab,base,k):
  while len(tab)<=k:tab.append(mul(tab[-1],base))
  return tab[k]
 def evaluator(mode):
  cache={}
  def evaluate(c):
   key=json.dumps(c,sort_keys=True,separators=(',',':'))
   if key in cache:return cache[key]
   def pol(row):
    out=P0
    for m,v in row:
     assert len(m)>=2 and not any(m[2:])
     a=power(hp,h,int(m[0]))if mode=='hu'else(n**int(m[0]),z)
     b=power(up,u,int(m[1]));out=add(out,scale(mul(a,b),K(v)))
    return out
   value=div(add(pol(c['real']),scale(pol(c['imag']),ii)),pol(c['den']));cache[key]=value;return value
  return evaluate
 ev=evaluator('nu');eh=evaluator('hu')
 atlas=archive('certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz')['fresh_global_regular_quadratic_position_seven_tensor_source']
 original=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source']
 frame=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source']
 gl=archive('certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz')
 def even(c):
  a,b=ev(c);assert not b;return a
 Cb=[[[even(c)for c in row]for row in cb]for cb in original['actual_C_basis']]
 F=[[even(c)for c in row]for row in frame['actual_descended_frame']]
 T=[[ev(c)for c in row]for row in gl['fresh_final_actual_C_to_original_global_phase_unit_change']['actual_global_phase_change']]
 B=[[eh(c)for c in row]for row in atlas['actual_C_phase_from_seven_tensor_phases']]
 R=[[eh(c)for c in row]for row in atlas['actual_seven_projection_rows']]
 print('ACTUAL_RS_INHERITED_SOURCE_SUBSTITUTED',time.monotonic()-st,K.multiplications,flush=True)
 # Subtract the nil direction, then divide by the unit ell=e3-e1/(t-2).
 hu=div(h,u);hplusu=div(add(h,P1),u)
 eraw=[add(P1,hu),scale(hplusu,-o),div(add(hu,scale(P1,-o)),xi),div(hplusu,xi)]
 ell=add(eraw[3],scale(eraw[1],-1/(t-2)))
 physical=[div(eraw[0],ell),P0,div(eraw[2],ell),P1]
 e=[4*s*(1-r*s)/(1-s)**2,z,s*(r-1)/(1-s),o];v=[z,t-2,z,o];a=[-o,z,(1-s)/(4*s),z]
 assert physical==[(c,z)for c in e]
 assert ((1-s)/(4*s))*e[0]+e[2]==1
 vscale=div(add(P1,inv(u)),xi)
 assert [P0,add(P1,scale(inv(u),-o)),P0,vscale]==[scale(vscale,c)for c in v]
 gv=[sum((((1-ii)*v[a]*e[b]-(1+ii)*e[a]*v[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)if F[4*a+b][j]),z)/ii for j in range(12)]
 assert all(not c.imag for c in gv)
 M=[[sum((cb[a][b]*gv[b]for b in range(12)if cb[a][b]and gv[b]),z)for cb in Cb]for a in range(12)]
 for i,j in itertools.product(range(12),range(7)):
  value=P0
  for k in range(12):
   if M[i][k]and any(B[k][j]):value=add(value,scale(B[k][j],M[i][k]))
  assert value==P0,(i,j)
 for i,j in itertools.product(range(7),repeat=2):
  value=P0
  for k in range(12):
   if any(R[i][k])and any(B[k][j]):value=add(value,mul(R[i][k],B[k][j]))
  assert value==(K(int(i==j)),z),(i,j)
 assert all(not sum((v[a]*v[b]*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),z)for j in range(12))
 assert gv[10]==8*s/(1-s),str(gv[10].raw)
 factor=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]]
 units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 1','r^2*s + 3'}
 normalizations=[]
 for p in [ell,vscale]:
  norm=mul(p,(p[0],-p[1]));assert not norm[1]and norm[0]
  q=norm[0]*norm[0].conjugate();assert not q.imag
  rec=[factor(q.real),factor(q.den)];assert{f for row in rec for f,e in row}<=units;normalizations.append(rec)
 D=K.context.constant(1)
 rows=M+F+[co for cb in Cb for co in cb]+[[c for pair in row for c in pair]for mat in [B,R,T]for row in mat]
 for row in rows:
  for c in row:D=D*(c.den//D.gcd(c.den))
 poles=factor(D);assert{f for f,e in poles}<=units,poles
 ep=lambda p:list(map(encode,p));em=lambda m:[[ep(c)for c in row]for row in m]
 out={'status':'EXACT_GENERAL_QUADRATIC_PARENT_J_QUOTIENT_ACTUAL_RS_SOURCE_WITH_ORIGINAL_FULL_SEVEN_COVER','parameters':['r','s'],'quadratic_generator_square':'s','actual_n':encode(n),'actual_t':encode(t),'actual_u_even_y_odd':ep(u),'actual_h_even_y_odd':ep(h),'actual_parent_matrix_M':[[encode(c)for c in row]for row in M],'actual_C_basis':[[[encode(c)for c in row]for row in cb]for cb in Cb],'actual_descended_frame':[[encode(c)for c in row]for row in F],'actual_global_phase_T_even_y_odd':em(T),'actual_inherited_full_seven_B_even_y_odd':em(B),'actual_inherited_full_seven_leftinverse_even_y_odd':em(R),'actual_real_nil_v':list(map(encode,v)),'actual_real_parent_e':list(map(encode,e)),'actual_real_AC_complement_a':list(map(encode,a)),'actual_parent_normalization_ell_even_y_odd':ep(ell),'actual_nil_normalization_even_y_odd':ep(vscale),'actual_normalization_norm_factors':normalizations,'actual_unit_kernel_index':10,'actual_unit_kernel_coefficient':encode(gv[10]),'actual_parent_common_kernel_g_div_i':list(map(encode,gv)),'all84_actual_parent_kernel_even_y_odd_coefficients_exact_zero':True,'all49_actual_inherited_leftinverse_even_y_odd_coefficients_exact_identity':True,'all12_nil_square_coefficients_exact_zero':True,'physical_parent_normalized_by_unit_e3_without_e0_gate':True,'actual_all_source_denominator_factors':poles,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st}
 signal.alarm(0);(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(out['status'],'poles',poles,'normalizations',normalizations,'products',K.multiplications,'maxdegree',K.max_degrees,'seconds',time.monotonic()-st,flush=True)
 return out


if __name__=='__main__':run()
