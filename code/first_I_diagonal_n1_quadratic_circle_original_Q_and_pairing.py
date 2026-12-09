"""Fresh original15Q and nilpluspairing on global circle seven source.

Keep Gaussian coefficients together;do not assume real/imag vanishing.
Native100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_polynomial_seven_source.json'));a=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_seven_source.json'));K=Field(sp.Symbol('r'));z,o=K.zero,K.one;ii=K('I')
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 B=[[dec(c)for c in row]for row in s['actual_polynomial_kernel_B']];scales=list(map(dec,s['actual_phase_unit_scales']));T=[[dec(c)for c in row]for row in a['actual_global_phase_T']];raw=[[sum((T[i][j]*B[j][h]*scales[h]for j in range(12)if T[i][j]and B[j][h]),z)for h in range(7)]for i in range(12)];t=dec(a['circle_t']);m1=[tuple(int(i==j)for i in range(7))for j in range(7)];rows=[{m:c for m,c in zip(m1,row)if c}for row in raw]
 @functools.cache
 def product(i,j):
  out={}
  for m,c in rows[i].items():
   for n,d in rows[j].items():mm=tuple(a+b for a,b in zip(m,n));out[mm]=out.get(mm,z)+c*d
  return out
 qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];Q=[]
 for text in texts:
  row={}
  for m,c in fmpq_mpoly(text,ctx).to_dict().items():
   i,j=[k for k,e in enumerate(m[:12])for unused in range(int(e))];co=K(c)*t**int(m[14])
   for mm,v in product(min(i,j),max(i,j)).items():row[mm]=row.get(mm,z)+co*v
  Q.append({m:c for m,c in row.items()if c})
 D=K.context.constant(1)
 for row in Q:
  for c in row.values():D=D*(c.den//D.gcd(c.den))
 clear=lambda c:K(GaussianMultivariateFraction(K.native,c.real*(D//c.den),c.imag*(D//c.den),K.native.polynomial_one));Q=[{m:clear(c)for m,c in row.items()}for row in Q]
 F=[[dec(c)for c in row]for row in a['actual_descended_frame']];C=[[[dec(c)for c in co]for co in row]for row in s['actual_phase_scaled_polynomial_full_C']];v=list(map(dec,a['actual_real_nil_v']));e=list(map(dec,a['actual_real_parent_e']));V=[[sum((v[i]*F[4*i+j][k]for i in range(4)if v[i]and F[4*i+j][k]),z)for k in range(12)]for j in range(4)];pair=[[[sum((V[i][aa]*C[aa][bb][h]*V[j][bb]for aa,bb in itertools.product(range(12),repeat=2)if V[i][aa]and C[aa][bb][h]and V[j][bb]),z)for h in range(7)]for j in range(4)]for i in range(4)];assert all(pair[i][j][h]==-pair[j][i][h]for i,j,h in itertools.product(range(4),range(4),range(7)));assert all(not sum((pair[i][j][h]*vv[j]for j in range(4)),z)for vv in[v,e]for i,h in itertools.product(range(4),range(7)));beta=[c/(1-ii)for c in pair[1][2]];assert all(not c.imag for c in beta);DB=K.context.constant(1)
 for c in beta:DB=DB*(c.den//DB.gcd(c.den))
 betaclear=[K(GaussianMultivariateFraction(K.native,c.real*(DB//c.den),K.native.polynomial_zero,K.native.polynomial_one))for c in beta];factors=lambda pp:[(str(f/f.leading_coefficient()),int(ex))for f,ex in pp.factor()[1]];qf,bf=factors(D),factors(DB);assert{f for f,e in qf+bf}<={'r','r - 1','r + 1','r^2 + 1'}
 out={'status':'EXACT_ORIGINAL_QUADRATIC_CIRCLE15Q_AND_FULL_NIL_PLUS_PAIRING','actual_original15Q_unit_cleared':[[[list(m),encode(c)]for m,c in sorted(row.items())]for row in Q],'actual_Q_clearing_unit_factors':qf,'actual_full_nil_plus_pairing':[[[encode(c)for c in co]for co in row]for row in pair],'actual_beta12_div_one_minus_i_unit_cleared':list(map(encode,betaclear)),'actual_beta_clearing_unit_factors':bf,'all112_actual_pairing_coefficients_freshly_generated':True,'both_parent_vectors_in_actual_pairing_kernel_exact':True,'original_Q_Gaussian_coefficients_kept_together':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_original_Q_and_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',K.multiplications,'degrees',K.max_degrees,'units',qf,bf,flush=True);return out

if __name__=='__main__':run()
