"""Bounded QQ(s)[r] small five-column module reduction/saturation candidate."""
import json,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();src=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz')['fresh_actual_constant_determinant48_adapted_coordinates'];C=fmpq_mpoly_ctx.get(('r','s'));rows=[]
 for i in range(12):
  for j in range(i+1,12):
   row=[]
   for v in src['actual_adapted_unit_normalized_polynomial_C'][i][j]:
    assert not v['imag']and v['den']==[[[0,0],'1']];poly=C.from_dict({tuple(m):fmpq(co)for m,co in v['real']});assert max(poly.degrees())<=100 and len(poly.to_dict())<=100000;row.append(str(poly))
   rows.append(row)
 text='ring R=(0,s),(r),dp;short=0;option(redSB);matrix A[66][5]='+','.join(v for row in rows for v in row)+';module B=module(A);print("SMALL_FIVE_MODULE_START");module G=std(B);print("BASIS_DEGREES");int i;for(i=1;i<=size(G);i++){deg(G[i]);};print("QUOTIENT_START");module H=std(quotient(G,ideal(r^2*s-1)));print("QUOTIENT_DEGREES");for(i=1;i<=size(H);i++){deg(H[i]);};print("LIFT_START");matrix W=lift(B,(r^2*s-1)*H);print("ACTUAL_ERROR");A*W-(r^2*s-1)*matrix(H);print("H_ENTRIES_BEGIN");int j;matrix HH=matrix(H);for(i=1;i<=nrows(HH);i++){for(j=1;j<=ncols(HH);j++){print(HH[i,j]);}};print("H_ENTRIES_END");print("W_ENTRIES_BEGIN");for(i=1;i<=nrows(W);i++){for(j=1;j<=ncols(W);j++){print(W[i,j]);}};print("W_ENTRIES_END");quit;\n';path=ROOT/'work/after_threeL_five_module_r_saturation.sing';path.write_text(text);print('SMALL_MODULE_INPUT_BYTES',len(text),'seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':run()
