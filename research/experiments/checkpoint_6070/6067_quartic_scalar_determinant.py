from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');from exact_parameter_fraction import RF,PC,ZERO,ONE
from flint import fmpz_mpoly
s=json.load(open('work/6063_four_quartic_membership_state.json'));rows=s['completed_relations'];M=[[RF(fmpz_mpoly(c[0],PC),fmpz_mpoly(c[1],PC))for c in r['quartic_coefficients']]for r in rows];start=time.monotonic();det=ONE;swaps=0
for i in range(4):
 j=next(j for j in range(i,4)if M[j][i]);M[i],M[j]=M[j],M[i]
 if i!=j:det=-det;swaps+=1
 p=M[i][i];det=det*p
 for j in range(i+1,4):
  if not M[j][i]:continue
  c=M[j][i]/p
  for a in range(i+1,4):M[j][a]=M[j][a]-c*M[i][a]
  M[j][i]=ZERO
 print('SCALAR_DET_PIVOT',i,'degrees',list(det.num.degrees()),list(det.den.degrees()),'terms',det.complexity(),'seconds',time.monotonic()-start,flush=True)
assert det
factorizations=[]
for p in[det.num,det.den]:
 c,fs=p.factor();q=PC.constant(c)
 for f,e in fs:q*=f**e
 assert q==p;factorizations.append({'content':str(c),'factors':[[str(f),e]for f,e in fs]})
v=int(det.num(8,9))%1009*pow(int(det.den(8,9))%1009,-1,1009)%1009;assert v==674
report={'status':'PASS_EXACT_QUARTIC_COEFFICIENT_DETERMINANT_AND_FACTORIZATION_ONLY_NOT_ALL_CLOSED_EXTENSION','determinant':det.encode(),'factorizations':factorizations,'point_determinant_mod1009':v,'seconds':time.monotonic()-start};Path('work/6067_quartic_scalar_determinant.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-start,flush=True)
