"""Constant determinant48 polynomial adapted coordinates for recognition."""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
PRIOR='certificates/first_I_diagonal_after_threeL_global_five_source_and_primitive_two_row_constructed_recognition_target.json.gz'
def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=archive(PRIOR);K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 A,B=[[dec(v)for v in row]for row in src['fresh_primitive_real_rank2_recognition_rows']['actual_polynomial_rows_A_B']];C=[(b-a)/(s+1)for a,b in zip(A,B)];assert C==[2*(s*s-10*s+1),-2*(s-11),o,K(2),K(-6)]and B[2]==-4 and B[4]==3*B[3];H=[[K(int(j==i))for j in range(5)]for i in range(2)]+[[z,z,z,o,K(3)],C,B];inv=[[z]*5 for i in range(5)];inv[0][0]=o;inv[1][1]=o;inv[2]=[B[0]/4,B[1]/4,B[3]/4,z,-o/4];inv[4]=[(C[0]+inv[2][0])/12,(C[1]+inv[2][1])/12,(2+inv[2][2])/12,-o/12,inv[2][4]/12];inv[3]=[-3*v for v in inv[4]];inv[3][2]+=1
 assert all(sum((H[i][k]*inv[k][j]for k in range(5)),z)==int(i==j)for i,j in itertools.product(range(5),repeat=2));assert all(not v.imag and v.den==K.native.polynomial_one for mat in[H,inv]for row in mat for v in row)
 # This3x3 determinant is the lower block after the first two identity rows.
 a,b,c=H[2][2:];d,e,f=H[3][2:];g,h,i=H[4][2:];det=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);assert det==48
 orig=src['fresh_original_allclosed_five_source_and_split_constructed_plane'];CP=[[[dec(c)for c in co]for co in row]for row in orig['actual_polynomial_C_five_source']];adapt=[[[sum((co[k]*inv[k][j]for k in range(5)if co[k]and inv[k][j]),z)for j in range(5)]for co in row]for row in CP];norm=[];unit_records=[];allowed={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'}
 for col in range(5):
  gg=K.context.constant(0)
  for row in adapt:
   for co in row:assert not co[col].imag and co[col].den==K.native.polynomial_one;gg=gg.gcd(co[col].real)
  unit=K.context.constant(1);rec=[]
  for factor,power in gg.factor()[1]:
   if str(factor/factor.leading_coefficient())in allowed:unit*=factor**int(power);rec.append([str(factor/factor.leading_coefficient()),int(power)])
  norm.append(K(GaussianMultivariateFraction(K.native,unit,K.native.polynomial_zero,K.native.polynomial_one)));unit_records.append(rec)
 normalized=[[[c/norm[j]for j,c in enumerate(co)]for co in row]for row in adapt];assert all(not c.imag and c.den==K.native.polynomial_one for row in normalized for co in row for c in co);change=[[inv[i][j]/norm[j]for j in range(5)]for i in range(5)];assert all(sum((H[i][k]*change[k][j]for k in range(5)),z)==(1/norm[j]if i==j else 0)for i,j in itertools.product(range(5),repeat=2))
 degrees=[max(int(co[j].real.degrees()[0])for row in normalized for co in row)for j in range(5)];out={'status':'EXACT_CONSTANT_DETERMINANT48_ADAPTED_FIVE_SOURCE_RECOGNITION_COORDINATES','parameters':['r','s'],'actual_primitive_polynomial_recognition_rows_C_B':[[encode(v)for v in row]for row in[C,B]],'new_five_coordinates':['w0','w1','w3+3*w4','C','B'],'actual_polynomial_coordinate_matrix_H':[[encode(v)for v in row]for row in H],'actual_polynomial_inverse':[[encode(v)for v in row]for row in inv],'all25_polynomial_inverse_coefficients_exact_identity':True,'actual_coordinate_determinant':encode(det),'constructed_plane_iff_last_two_new_coordinates_zero_allclosed':True,'actual_baseunit_column_contents_removed':unit_records,'actual_final_column_change_from_original_five':[[encode(v)for v in row]for row in change],'actual_adapted_unit_normalized_polynomial_C':[[[encode(v)for v in co]for co in row]for row in normalized],'actual_adapted_C_column_rdegrees':degrees,'scope':'Allregularclosedrs;constructedrank3planeexactlylasttwoadaptedphaseszero. Noextra scalar orphase minor inverted. ActualPf/P/beta=>lasttwozero stillOPEN.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_constant_coordinate_recognition.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CONSTANT_DET48_ADAPTED_RECOGNITION','degrees',degrees,'unitcontents',unit_records,'products',K.multiplications,'maxdegree',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
