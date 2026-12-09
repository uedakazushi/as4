"""Audit the final actual-C to original global-phase change at n0/n1.

Keep the existing generic tensor identities; prove their FINAL source
expressions regular and the actual phase change invertible allclosed.
Source100/40000bit; scalar1600/250000bit;100k terms/1mproducts;
120s/600s/2GiB. No generic phase eigenframe determinant is specialized.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];K=ScalarField(*sp.symbols('n u'));z,o=K.zero,K.one
 def dec(c):
  pp=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 T=[[dec(c)for c in row]for row in s['original_global_phase_from_actual_C_phase']];D=K.context.constant(1)
 for row in s['actual_descended_frame']+[row for cb in s['actual_C_coefficient_basis']for row in cb]+s['original_global_phase_from_actual_C_phase']:
  for c in row:
   den=K.context.from_dict({tuple(m):fmpq(v)for m,v in c['den']});D=D*(den//D.gcd(den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];AA=[list(row)for row in T];order=list(range(12));det=o
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(12):
  _,i,j=min((score(AA[i][j]),i,j)for i in range(k,12)for j in range(k,12)if AA[i][j])
  if i!=k:AA[k],AA[i]=AA[i],AA[k];det=-det
  if j!=k:
   for row in AA:row[k],row[j]=row[j],row[k]
   order[k],order[j]=order[j],order[k];det=-det
  a=AA[k][k];det*=a;AA[k]=[c/a for c in AA[k]]
  for i in range(k+1,12):
   a=AA[i][k]
   if a:AA[i]=[c-a*d for c,d in zip(AA[i],AA[k])]
 assert det;norm=det*det.conjugate();assert not norm.imag
 factors=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]];nf,df=factors(norm.real),factors(norm.den);allowed={'u','u - 1','u + 1','u^2 + 1','n + 1','n - 3'};assert {f for f,e in poles+nf+df}<=allowed
 out={'status':'EXACT_FINAL_ORIGINAL_PHASE_REFRAME_IS_A_GLOBAL_UNIT_INCLUDING_N0_N1','parameters':['n','u'],'actual_final_source_denominator_factors':poles,'actual_global_phase_change':[[encode(c)for c in row]for row in T],'actual_phase_change_determinant':encode(det),'actual_determinant_gaussian_norm':encode(norm),'actual_determinant_norm_numerator_factors':nf,'actual_determinant_norm_denominator_factors':df,'all_final_source_poles_and_phase_determinant_are_structural_units_including_n0_n1':True,'continuation_logic':'The pinned generic original tensor/frame identities are exact rational-function identities. All FINAL sourceframes,C coefficient bases,and originalphase changes have only the recorded structural-unit denominators. Thus the same tensor identities specialize at n0/n1 even though an abandoned intermediate phase eigenframe did not. The actual phase change has the recorded unit determinant,so the old actualC twelve source is the entire original global twelve source at these closed values once the direct constant cyclic54minor is supplied.','scalar_products':K.multiplications,'scalar_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_global_actual_C_reframe_unit_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'det',str(det.raw),'poles',poles,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
