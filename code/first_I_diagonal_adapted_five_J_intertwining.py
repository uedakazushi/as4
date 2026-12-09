"""Actual globalJ intertwining for the adapted five-source, bothycomponents.

If true,knownpolynomialQ15reflectionclosure justifies BOTHrealcomponent
necessaryequations afterThreeL,without any scalar/phase minor gate.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));g=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz');old=g['fresh_allclosed_five_source_and_split_constructed_plane']['fresh_original_allclosed_five_source_and_split_constructed_plane'];new=g['fresh_actual_constant_determinant48_adapted_coordinates'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;n=(3+r*r*s)/(1-r*r*s);t=2*(1+s)/(1-s)
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 T=[[tuple(map(dec,pair))for pair in row]for row in old['actual_original_top_five_source']];change=[[dec(c)for c in row]for row in new['actual_final_column_change_from_original_five']];TT=[]
 for row in T:
  vals=[]
  for j in range(5):
   vals.append(tuple(sum((row[k][part]*change[k][j]for k in range(5)if row[k][part]and change[k][j]),z)for part in range(2)))
  TT.append(vals)
 jd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');cc=fmpq_mpoly_ctx.get(('x','y','t'))
 def scalar(text):return sum((K(c)*n**(m[0]+m[1])*t**m[2]for m,c in fmpq_mpoly(text,cc).to_dict().items()),z)
 J=[[scalar(text)for text in row]for row in jd['reflection_T']];assert all(sum((J[i][k]*J[k][j]for k in range(12)if J[i][k]and J[k][j]),z)==int(i==j)for i,j in itertools.product(range(12),repeat=2))
 failed=[]
 for i,j,part in itertools.product(range(12),range(5),range(2)):
  value=sum((J[i][k]*TT[k][j][part]for k in range(12)if J[i][k]and TT[k][j][part]),z);rhs=TT[i][j][part]*(1 if part==0 else-1)
  if value!=rhs:failed.append([i,j,part])
 assert not failed,('actual_J_intertwining_failed',failed[:10]);out={'status':'EXACT_ACTUAL_ADAPTED_FIVE_SOURCE_J_EVEN_ODD_INTERTWINING_ALL_CLOSED','all144_J_involution_and120_intertwining_coefficients_exact':True,'actual_original_J_matrix':[[encode(c)for c in row]for row in J],'actual_original_top_adapted_five_even_odd':[[[encode(c)for c in pair]for pair in row]for row in TT],'native_products':K.multiplications,'native_max_degree':K.max_degrees,'scope':'TT(-y)=J_top*TT(y)withfivephasesfixed. TogetherwithoriginalQ15positiveJclosureconstantden1andprovedunitcontentdivisions,thismakesbothnormalizedQeven/oddcomponentsnecessaryatEVERYoriginalASpoint,yunit. NoUnsupportedSplitting.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/adapted_five_J_intertwining.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ACTUAL_GLOBAL_FIVE_J_INTERTWINING','products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
