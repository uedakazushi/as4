from pathlib import Path
import json,gzip,time,sys
from flint import nmod_poly
st=time.monotonic();p=int(sys.argv[1])if len(sys.argv)>1 else 1009;n=int(sys.argv[2])if len(sys.argv)>2 else 512;src=Path('work/3459_first_form_Hensel_'+str(p)+'_'+str(n)+'.json.gz');d=json.loads(gzip.decompress(src.read_bytes()));f=[nmod_poly(c,p)for c in d['charpoly_series']];coords=[[nmod_poly(c,p)for c in r]for r in d['coordinate_series']];zero=nmod_poly([],p);one=nmod_poly([1],p);xp=nmod_poly([0,1],p);df=[f[j]*j for j in range(1,13)];traces=[]
for row in coords:
 prod=[zero for _ in range(23)]
 for i,a in enumerate(row):
  for j,b in enumerate(df):
   if a and b:prod[i+j]=(prod[i+j]+a*b).truncate(n)
 for deg in range(22,11,-1):
  co=prod[deg]
  if co:
   for i,c in enumerate(f[:12]):prod[deg-12+i]=(prod[deg-12+i]-co*c).truncate(n)
 traces.append(prod[:12])
def pade(series):
 if not series:return{'num':[],'den':[1],'valid':True}
 fit=n-16;r0=xp**fit;r1=series.truncate(fit);t0=zero;t1=one
 while r1 and r1.degree()>=fit//2:q,rem=divmod(r0,r1);r0,r1=r1,rem;t0,t1=t1,t0-q*t1
 gg=r1.gcd(t1);r1=r1//gg;t1=t1//gg;assert t1[0];scale=pow(int(t1[0]),-1,p);r1*=scale;t1*=scale;return{'num':list(map(int,r1)),'den':list(map(int,t1)),'valid':not(series*t1-r1).truncate(n)}
fits=[[pade(c)for c in row]for row in traces];allfit=[c for r in fits for c in r];out={'status':'GF_TRACE_RUR_DISCOVERY_NOT_QQ_PROOF','prime':p,'order':n,'coordinate_representation':'v_j = g_j(x,z)/f_z(x,z) in Fp(x)[z]/f, f monic12','charpoly_rational_coefficients':d['charpoly_rational_coefficients'],'trace_coordinate_rational_coefficients':fits,'invalid_count':sum(not c['valid']for c in allfit),'max_numerator_degree':max(len(c['num'])-1 for c in allfit),'max_denominator_degree':max(len(c['den'])-1 for c in allfit),'seconds':time.monotonic()-st};Path('work/3463_first_form_trace_'+str(p)+'_'+str(n)+'.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()));print('TRACE_RUR_FITS',out['invalid_count'],out['max_numerator_degree'],out['max_denominator_degree'],time.monotonic()-st,flush=True)
