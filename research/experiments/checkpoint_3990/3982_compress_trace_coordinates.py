from pathlib import Path
import gzip,json,time,functools,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3979_parsed_trace_functions.json.gz').read_bytes()));C=fmpq_mpoly_ctx.get(('x','y','t'));z=C.constant(0);o=C.constant(1);AA=[(fmpq_mpoly(n,C),fmpq_mpoly(d,C))for n,d in D['functions']]
def lcmden(rows):
 d=o
 for n,e in rows:d=d*(e//d.gcd(e))
 return d/d.leading_coefficient()
s0=lcmden(AA[:6]);f=[n*(s0//d)for n,d in AA[:6]];outs=[]
for i in range(8):
 rows=AA[6+6*i:12+6*i];den=lcmden(rows);nn=[n*(den//d)for n,d in rows];p1=[(s0*nn[k-1]if k else z)-nn[5]*f[k]for k in range(6)];p2=[(s0*p1[k-1]if k else z)-p1[5]*f[k]for k in range(6)];cols=[nn,p1,p2];w=[cols[1][4]*cols[2][5]-cols[2][4]*cols[1][5],cols[2][4]*cols[0][5]-cols[0][4]*cols[2][5],cols[0][4]*cols[1][5]-cols[1][4]*cols[0][5]];ss=[w[0],s0*w[1],s0*s0*w[2]];g=functools.reduce(lambda a,b:a.gcd(b),ss);assert g;ss=[a//g for a in ss];rn=[s0*s0*nn[k]*ss[0]+s0*p1[k]*ss[1]+p2[k]*ss[2]for k in range(6)];assert not rn[4]and not rn[5];dd=s0*s0*den;gg=functools.reduce(lambda a,b:a.gcd(b),rn[:4],dd);rn=[a//gg for a in rn[:4]];ss=[a*(dd//gg)for a in ss];common=functools.reduce(lambda a,b:a.gcd(b),rn+ss);rn=[a//common for a in rn];ss=[a//common for a in ss];rec={'coordinate':i,'h_numerator_coefficients':list(map(str,rn)),'h_denominator_coefficients':list(map(str,ss)),'numerator_coefficient_degrees':[list(a.degrees())for a in rn],'denominator_coefficient_degrees':[list(a.degrees())for a in ss]};outs.append(rec);print('PADE_COORDINATE',i,'Nterms',[len(a)for a in rn],'Dterms',[len(a)for a in ss],'degreesN',rec['numerator_coefficient_degrees'],'degreesD',rec['denominator_coefficient_degrees'],'seconds',time.monotonic()-st,flush=True);Path('work/3982_compressed_trace_coordinates.json').write_text(json.dumps({'status':'EXACT_PADE_COMPRESSION_DERIVED_FROM_PROPOSALS_ONLY_NO_SOURCE_IDENTITY','records':outs,'sextic_denominator':str(s0),'sextic_numerator_coefficients':list(map(str,f))+[str(s0)],'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
