from pathlib import Path
import sys,json,itertools,functools,struct,math,time,hashlib
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,fmpq_mpoly_ctx
st=time.monotonic();root=Path.cwd();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete.json'));data=fresh_mu3_curve_sources(root,inp);ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('u'+str(j)for j in range(8)));q,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);cs=-min(e for ts in data['C_coefficients'].values()for m,e,c in ts);qshifts=[]
def terms(ts,shift):
 dd={}
 for m,e,c in ts:
  if m[8]:continue
  mm=(int(e)+shift,)+tuple(m[:8]);assert mm[0]>=0;dd[mm]=dd.get(mm,fmpq(0))+fmpq(c)
 return ctx.from_dict(dd)
C=[[zero]*12 for _ in range(12)]
for key,ts in data['C_coefficients'].items():
 i,j=map(int,key.split(','));C[i][j]=terms(ts,cs);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[]
for r in data['quadric_coefficients']:
 shift=-min(e for m,e,c in r['terms']);qshifts.append(shift);Q.append(terms(r['terms'],shift))
P=pf(tuple(range(6)));pairs=list(itertools.combinations_with_replacement(range(8),2));pfsets=list(itertools.combinations(range(12),8));polys=[a*u[i]*u[j]for a in Q for i,j in pairs]+[pf(ix)for ix in pfsets];ns=len(polys);assert ns==1035;polys+=[P*v for v in u];out=Path('work/4338_boundary_QQ_M4.bin');scales=[]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,8))
 for j,poly in enumerate(polys):
  dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
  for m,c in dd.items():
   row=sum(int(e)<<(4*k)for k,e in enumerate(m[1:]));groups.setdefault(row,[]).append((int(m[0]),int(c*lc)))
  f.write(struct.pack('<II',j if j<ns else 10000+j-ns,len(groups)))
  for row,ts in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'FRESH_QQ_UNIVARIATE_BOUNDARY_M4_ALL1035_SOURCES_EIGHT_P_U_TARGETS','source_columns':ns,'target_columns':8,'C_common_q_exponent_shift':cs,'Q_individual_q_exponent_shifts':qshifts,'column_integer_multipliers':scales,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4338_boundary_QQ_M4.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],meta['bytes'],meta['seconds'],flush=True)
