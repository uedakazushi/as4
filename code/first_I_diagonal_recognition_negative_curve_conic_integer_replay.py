"""Native FULL QQ[s] positive P*coniccomponent proof on rm1/rsm1.
All21phase coefficients,integerconvolution;no point verification.
1mproducts/24000degree/40000bit/100kterms/120s/600s/2GiB.
"""
import argparse,json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz_poly
from first_I_diagonal_recognition_negative_curve_conic_matrix import build
from first_I_reflected_regular_points import ROOT,archive

def run(path):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));can=archive(path);data=build(can['point'],can['variant']);chosen=data['field_metadata']['actual_source_column_indices'];assert chosen==can['matrix_metadata']['actual_source_column_indices']and data['pinned_inputs']==can['pinned_inputs'];Q=fmpq_poly(list(map(fmpq,can['Q_in_s'])));Wq=[{i:fmpq_poly([dict((j,fmpq(c))for j,c in co).get(k,0)for k in range(max(j for j,c in co)+1)])for i,co in wh}for wh in can['weights']];used=sorted({i for wh in Wq for i in wh});Dw=math.lcm(int(Q.denom()),*(int(q.denom())for wh in Wq for q in wh.values()));Df=math.lcm(*(int(q.denom())for j in used for q in data['all_columns'][chosen[j]].values()),*(int(q.denom())for tar in data['all_targets']for q in tar.values()));products=0;maxbits=max(Dw.bit_length(),Df.bit_length());maxdegree=0;zero=fmpz_poly([])
 def bound(p):
  nonlocal maxbits,maxdegree
  maxbits=max(maxbits,int(p.height_bits()));maxdegree=max(maxdegree,int(p.degree()));assert maxbits<=40000 and maxdegree<=24000 and len(p)<=100000;return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def integer(q,D):return mul(q.numer(),fmpz_poly([D//int(q.denom())]))
 W=[{j:integer(q,Dw)for j,q in wh.items()}for wh in Wq];q=integer(Q,Dw);sums=[[zero for _ in range(21)]for h in range(2)]
 for j in used:
  for phase,source in data['all_columns'][chosen[j]].items():
   F=integer(source,Df)
   for h in range(2):
    if j in W[h]:sums[h][phase]=bound(sums[h][phase]+mul(W[h][j],F))
 for h in range(2):
  signal.alarm(120)
  for phase in range(21):assert sums[h][phase]==mul(q,integer(data['all_targets'][h].get(phase,fmpq_poly([])),Df)),('actual_polar_curve_betaP_identity',h,phase)
  print('PASS_POLAR_CURVE_CONIC_ALL21_PHASE_INTEGER_IDENTITY',can['point'],can['variant'],h,'products',products,'bits',maxbits,'degree',maxdegree,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_POLAR_CURVE_ORIGINAL_REAL_Q_PF_POSITIVE_Q_TIMES_BETA_P_ELL_M','point':can['point'],'variant':can['variant'],'Q_in_s':can['Q_in_s'],'positive_weights':can['weights'],'all_two_times21_phase_and_all_s_coefficients_exact':True,'actual_source_column_indices':chosen,'actual_source_labels':data['field_metadata']['actual_source_labels'],'actual_source_beta_only_unit_normalization':data['field_metadata']['actual_only_workingunit_division_ledger'],'actual_beta_unit_bridge':data['field_metadata']['actual_beta_unit_bridge'],'native_integer_polynomial_products':products,'maximum_coefficient_bits':maxbits,'maximum_s_degree':maxdegree,'numeric_denominator_bits':[Dw.bit_length(),Df.bit_length()],'pinned_inputs':data['pinned_inputs'],'scope':'Onpriorprovedpolarcurveconstructedplane,necessaryrealQ/Pf andPunitforcebothactualconiccomponenttargetszeroawayQroots. Commonpolarcoverage neededbeforeallclosedclaim.','seconds':time.monotonic()-st};signal.alarm(0);assert out['seconds']<600;return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--candidate',required=True);a=ap.parse_args();out=run(a.candidate);(ROOT/f'work/recognition_polar_curve_{out["point"]}_{out["variant"]}_native.json').write_text(json.dumps(out,indent=2)+'\n')
