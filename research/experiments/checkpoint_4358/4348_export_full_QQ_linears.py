from pathlib import Path
import sys,json,itertools,functools,struct,math,time,hashlib
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,fmpq_mpoly_ctx
st=time.monotonic();root=Path.cwd();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete.json'));data=fresh_mu3_curve_sources(root,inp);ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('u'+str(j)for j in range(9)));q,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);cs=-min(e for ts in data['C_coefficients'].values()for m,e,c in ts);qshifts=[]
def terms(ts,shift):
 dd={}
 for m,e,c in ts:
  mm=(int(e)+shift,)+tuple(m[:9]);assert mm[0]>=0;dd[mm]=dd.get(mm,fmpq(0))+fmpq(c)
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
P=pf(tuple(range(6)));pairs=list(itertools.combinations_with_replacement(range(9),2));pfsets=list(itertools.combinations(range(12),8));polys=[a*u[i]*u[j]for a in Q for i,j in pairs]+[pf(ix)for ix in pfsets];ns=len(polys);assert ns==1170;
AA=json.load(open('work/4344_constructed_annihilator_linears.json'))['records'][-1];assert AA['degree_bound']==1 and AA['kernel_dimension']==2;LL=[]
for vector in AA['vectors']:
 linear=zero
 for pos,j in enumerate(AA['even_U_indices']):
  for e in range(2):linear+=fmpq(vector[2*pos+e])*q**e*u[j]
 LL.append(linear)
polys+=[P*linear for linear in LL];out=Path('work/4348_full_QQ_linear_M4.bin');scales=[]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,2))
 for j,poly in enumerate(polys):
  dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
  for m,c in dd.items():
   row=sum(int(e)<<(4*k)for k,e in enumerate(m[1:]));groups.setdefault(row,[]).append((int(m[0]),int(c*lc)))
  f.write(struct.pack('<II',j if j<ns else 10000+j-ns,len(groups)))
  for row,ts in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'FRESH_QQ_UNIVARIATE_FULL_M4_ALL1170_SOURCES_TWO_P_LINEAR_TARGETS','source_columns':ns,'target_columns':2,'C_common_q_exponent_shift':cs,'Q_individual_q_exponent_shifts':qshifts,'candidate_linear_targets':[str(v)for v in LL],'column_integer_multipliers':scales,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4348_full_QQ_linear_M4.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],meta['bytes'],meta['seconds'],flush=True)
