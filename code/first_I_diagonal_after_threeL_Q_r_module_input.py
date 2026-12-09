"""Small real coefficient module discovery QQ(s)[r], no necessity inference."""
import json,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();src=json.load(open(ROOT/'work/after_threeL_original15Q_unit_primitive.json'));C=fmpq_mpoly_ctx.get(('r','s'));pol=lambda row:str(C.from_dict({tuple(m):fmpq(v)for m,v in row}));columns=[[pol(pair[part])for pair in row]for row in src['actual_two_y_component_polynomial_coefficients']for part in range(2)];A=[[columns[j][i]for j in range(30)]for i in range(15)];s='ring R=(0,s),(r),dp;short=0;option(redSB);matrix A[15][30]='+','.join(v for row in A for v in row)+';module B=module(A);print("Q_MODULE_START");module G=std(B);print("Q_MODULE_DEGREES");int i;int j;for(i=1;i<=size(G);i++){deg(G[i]);};poly U=r*(r^2*s-1)*(r^2*s+3);module H=G;int step;for(step=1;step<=2;step++){H=std(quotient(H,ideal(U)));print("Q_SATURATION_DEGREES");step;for(i=1;i<=size(H);i++){deg(H[i]);};};print("Q_H_ENTRIES_BEGIN");matrix HH=matrix(H);for(i=1;i<=nrows(HH);i++){for(j=1;j<=ncols(HH);j++){print(HH[i,j]);}};print("Q_H_ENTRIES_END");print("Q_MODULE_END");quit;\n';path=ROOT/'work/after_threeL_Q_r_module.sing';path.write_text(s);print('Q_SMALL_MODULE_INPUT',len(s),time.monotonic()-st,flush=True)
if __name__=='__main__':run()
