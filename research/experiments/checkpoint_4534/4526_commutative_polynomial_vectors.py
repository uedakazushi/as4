from pathlib import Path
import json,itertools,time,struct,io,math,subprocess,functools,gzip
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();z=fmpq_poly([]);o=fmpq_poly([1]);q=fmpq_poly([0,1]);OUT=Path('work/4526_commutative_vectors');OUT.mkdir(exist_ok=True)
def ed(a,b):
 c,r=divmod(a,b);assert not r;return c
def lcm(a,b):return a*ed(b,a.gcd(b))
class Vec:
 def __init__(self,n,d=o):
  assert d
  h=d
  for a in n:
   h=h.gcd(a)
   if h.degree()==0:break
  n=[ed(a,h)for a in n];d=ed(d,h);lc=d.leading_coefficient();self.n=[a/lc for a in n];self.d=d/lc
 def iszero(self):return not any(self.n)
def vsum(ts,width):
 ts=[(a,v)for a,v in ts if a and not v.iszero()]
 if not ts:return Vec([z]*width)
 d=o
 for a,v in ts:d=lcm(d,v.d)
 ns=[z]*width
 for a,v in ts:
  mul=a*ed(d,v.d)
  for j,n in enumerate(v.n):
   if n:ns[j]=ns[j]+mul*n
 return Vec(ns,d)
src=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));D=json.load(open('work/4508_discriminant_mu3_sources.json'))
def groups(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[1:],{})[int(m[0])]=c
 return {m:fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])for m,cs in dd.items()}
Q=[groups(fmpq_mpoly(s,src))for s in D['Q']];allF=[groups(fmpq_mpoly(s,src))for s in D['Pf']];r=Path('work/4506_discriminant_mu3_PL_pivots.txt').read_text().splitlines();selected=[int(x.split()[0])-675 for x in r[1:]if int(x.split()[0])>=675];F=[allF[j]for j in selected];mult={1:[Vec([o if j==i else z for j in range(9)])for i in range(9)]};dims=[1,9];basis={0:[(0,)*9],1:[tuple(int(i==j)for i in range(9))for j in range(9)]};records=[]
@functools.cache
def image(ex):
 degree=sum(ex)
 if degree==0:return Vec([o])
 letter=max(j for j,e in enumerate(ex)if e);pre=list(ex);pre[letter]-=1;v=image(tuple(pre));vout=vsum([(a,mult[degree][9*b+letter])for b,a in enumerate(v.n)if a],dims[degree]);return Vec(vout.n,vout.d*v.d)
def generator_row(poly):
 terms=[];den=o
 for ex,c in poly.items():
  j=next(i for i,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;v=image(tuple(pre));terms.append((j,c,v));den=lcm(den,v.d)
 row={}
 for j,c,v in terms:
  mul=c*ed(den,v.d)
  for b,a in enumerate(v.n):
   if a:row[9*b+j]=row.get(9*b+j,z)+mul*a
 return {j:c for j,c in row.items()if c}
def export(rows,ncols,path):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344C,0,len(rows),0))
  for j,row in enumerate(rows):
   den=math.lcm(*(int(c.denominator)for p in row.values()for c in p.coeffs()));f.write(struct.pack('<II',j,len(row)))
   for col,p in sorted(row.items()):
    ts=[(e,int(c*den))for e,c in enumerate(p.coeffs())if c];f.write(struct.pack('<QI',col,len(ts)))
    for e,c in ts:s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
def saved_pivots(path):
 f=io.BytesIO(path.read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];assert r32()==0x41535056;out=[]
 for _ in range(r32()):
  pivot=r64();row={}
  for _ in range(r32()):
   col=r64();cs={}
   for _ in range(r32()):e,ln=r32(),r32();cs[e]=fmpq(int(f.read(ln)))
   row[col]=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])
  assert pivot in row;out.append((pivot,row))
 assert not f.read();return out
for degree in range(2,8):
 ncols=9*dims[-1];rows=[]
 for b in range(dims[degree-2]):
  for i,j in itertools.combinations(range(9),2):
   a=mult[degree-1][9*b+i];c=mult[degree-1][9*b+j];h=a.d.gcd(c.d);aa=ed(c.d,h);cc=ed(a.d,h);row={}
   for k,v in enumerate(a.n):
    if v:row[9*k+j]=row.get(9*k+j,z)+v*aa
   for k,v in enumerate(c.n):
    if v:row[9*k+i]=row.get(9*k+i,z)-v*cc
   if any(row.values()):rows.append({j:c for j,c in row.items()if c})
 for p in Q if degree==2 else F if degree==4 else []:
  row=generator_row(p)
  if row:rows.append(row)
 path=OUT/('d'+str(degree)+'_input.bin');export(rows,ncols,path);pivots=[]
 print('POLYNOMIAL_VECTOR_MATRIX_EXPORTED',degree,len(rows),ncols,'sec',time.monotonic()-start,flush=True)
 for run in range(10):
  prefix=OUT/('d'+str(degree)+'_run'+str(run));log=Path(str(prefix)+'.txt')
  with log.open('w')as f:rc=subprocess.run(['work/4525_native_saved_pivots',str(path),str(prefix),'70','--discover'],stdout=f,stderr=subprocess.STDOUT).returncode
  assert rc==0,('NATIVE_FAILED',degree,run,log);report=json.load(open(str(prefix)+'_report.json'));new=saved_pivots(Path(str(prefix)+'_pivot_rows.bin'));assert len(new)==report['exact_QQ_pivots'];pivots+=new;print('EXACT_FORWARD_PIVOTS',degree,run,len(pivots),report['status'],time.monotonic()-start,flush=True)
  if report['status']=='NO_SOURCE_PIVOT_TARGETS_REMAIN_UNPROVED' or len(new)==len(rows)and run==0:break
  path=Path(str(prefix)+'_state.bin')
 else:raise RuntimeError('TOO_MANY_NATIVE_SEGMENTS')
 keys=[k for k,row in pivots];assert len(keys)==len(set(keys));free=[j for j in range(ncols)if j not in set(keys)];width=len(free);co={j:Vec([o if a==k else z for a in range(width)])for k,j in enumerate(free)}
 for rk,row in reversed(pivots):
  vv=vsum([(-p,co[j])for j,p in row.items()if j!=rk],width);co[rk]=Vec(vv.n,vv.d*row[rk])
 print('REVERSE_COORDINATES_COMPLETE',degree,width,time.monotonic()-start,flush=True)
 for row in rows:
  assert vsum([(p,co[j])for j,p in row.items()],width).iszero(),('ORIGINAL_RELATION_NOT_ZERO',degree)
 mult[degree]=[co[j]for j in range(ncols)];dims.append(width);basis[degree]=[]
 for col in free:
  b,j=divmod(col,9);ex=list(basis[degree-1][b]);ex[j]+=1;basis[degree].append(tuple(ex))
 for j,ex in enumerate(basis[degree]):
  v=image(ex);assert v.d==o and v.n==[o if k==j else z for k in range(width)]
 def enc(p):return [str(c)for c in p.coeffs()]
 literal={'degree':degree,'ncols':ncols,'free_columns':free,'coordinates':[{'d':enc(co[j].d),'n':{str(k):enc(p)for k,p in enumerate(co[j].n)if p}}for j in range(ncols)]};Path(OUT/('d'+str(degree)+'_coordinates.json.gz')).write_bytes(gzip.compress(json.dumps(literal).encode(),mtime=0));records.append({'degree':degree,'dimension':width,'rank':len(pivots),'source_rows':len(rows),'seconds':time.monotonic()-start});print('PASS_FRESH_COMPLETE_COMMUTATIVE_QUOTIENT',degree,width,time.monotonic()-start,flush=True)
for j,pf in enumerate(allF):assert vsum([(p,image(ex))for ex,p in pf.items()],dims[4]).iszero(),('ORIGINAL_PF_NOT_ZERO',j)
print('PASS_ALL495_ORIGINAL_PF',time.monotonic()-start,flush=True)
qq,*w=src.gens();P=fmpq_mpoly(D['P'],src);L=[w[0]-2*w[4],2*qq*(qq+1)*w[1]+(1-7*qq*qq)*w[3]-qq*qq*w[8],2*(qq+1)*w[2]+(-5*qq*qq-6*qq+5)*w[3]+qq*qq*w[8],(-qq*qq-4*qq+3)*w[3]+4*(qq+1)*w[5]+qq*qq*w[8],(qq*qq+4*qq-3)*w[3]+4*qq*(qq+1)*w[6]-qq*qq*w[8],w[7]-qq*w[4]];results=[]
for power in [1,2]:
 for j,li in enumerate(L):
  poly=groups(P**power*li);v=vsum([(p,image(ex))for ex,p in poly.items()],dims[3*power+1]);results.append({'P_power':power,'linear_index':j,'zero_in_original_graded_quotient':v.iszero()});print('P_POWER_L',power,j,v.iszero(),time.monotonic()-start,flush=True)
report={'status':'EXACT_GENERIC_DISCRIMINANT_COMMUTATIVE_QUOTIENT','dimensions':dims,'degrees':records,'P_linear_results':results,'seconds':time.monotonic()-start};Path('work/4526_commutative_polynomial_vectors.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',dims,time.monotonic()-start,flush=True)
