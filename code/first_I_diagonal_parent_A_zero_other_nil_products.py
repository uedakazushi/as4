"""Actual other-nil pairing on seven beta phases; targets b*B_z entries."""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;zero=(z,z);x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));s=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));Cb=[[[a.decode(c)for c in row]for row in cb]for cb in x['actual_original_C_basis']];H=[[a.decode(c)for c in row]for row in x['actual_descended_dual_rows_HN_A_zero']];N=[[a.decode(c)for c in row]for row in s['actual_old12_from_seven_beta_phases']];prior=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source']
 def dec2(c):
  def pp(key):return a.C.from_dict({(m[0],m[1],0,0):fmpq(q)for m,q in c[key]})
  d=pp('den');return(a.norm(pp('real'),d),a.norm(pp('imag'),d))
 F=[[dec2(c)for c in row]for row in prior['actual_descended_frame']]
 def plus(A,B):return(a.add(A[0],B[0]),a.add(A[1],B[1]))
 def scale(A,c):return(a.mul(A[0],c),a.mul(A[1],c))
 def mul(A,B):return(a.sub(a.mul(A[0],B[0]),a.mul(A[1],B[1])),a.add(a.mul(A[0],B[1]),a.mul(A[1],B[0])))
 def total(values):
  ans=zero
  for v in values:ans=plus(ans,v)
  return ans
 contract={b:[total(scale(F[4*i+j][k],a.mul(H[1][i],H[b][j]))for i,j in itertools.product(range(4),repeat=2))for k in range(12)]for b in (0,2,3)};mons=list(map(tuple,s['actual_phase2_monomials']));mi={m:j for j,m in enumerate(mons)};records=[];targets=[];labels=[]
 for i,j in itertools.combinations((0,2,3),2):
  X,Y=contract[i],contract[j];old=[total(scale(mul(X[p],Y[q]),cb[p][q])for p,q in itertools.product(range(12),repeat=2)if cb[p][q][0]and X[p]!=zero and Y[q]!=zero)for cb in Cb];new=[total(scale(old[p],N[p][h])for p in range(12))for h in range(7)];records.append({'other_nil_pairing_entry':[i,j],'actual_old12_phase_coefficients':[[a.encode(v)for v in pair]for pair in old],'actual_seven_beta_phase_coefficients':[[a.encode(v)for v in pair]for pair in new]})
  for part in (0,1):
   row=[z for _ in mons]
   for h,v in enumerate(new):m=tuple(int(k==2)+int(k==h)for k in range(7));row[mi[m]]=a.add(row[mi[m]],v[part])
   targets.append(list(map(a.encode,row)));labels.append([i,j,part]);print('A0_OTHER_NIL_BETA_PRODUCT_TARGET',i,j,part,'gamma_support',[h for h,v in enumerate(new)if v[part][0]],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'ACTUAL_A0_SIX_BETA_TIMES_OTHER_NIL_PAIRING_COMPONENT_TARGETS_DEFINED','actual_other_nil_pairings':records,'actual_target_labels':labels,'actual_six_phase2_target_rows':targets,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'Targetdefinitiononly. IfALLproductsfollowfromoriginalQ/parentrows,originalASbeta_v_nonzero wouldforceB_z=0,contradictingknownrank2. Nozeroingnewformalcomplexcomponentsisassumed;positiveidentitiesforeachcomponentwouldsuffice.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_other_nil_products.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_DEFINED_A0_ACTUAL_OTHER_NIL_PAIRING_PRODUCTS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
