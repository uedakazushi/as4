from pathlib import Path
source=Path('work/3475_canonical_Newton_sampler.py').read_text();prefix=source[:source.index('f=[one]')];exec(compile(prefix,'all12_canonical_Newton_branches','exec'))
import itertools,json,gzip,time
start_table=time.monotonic();mons=[[]]+[[i]for i in range(11)]+[list(t)for t in itertools.combinations_with_replacement(range(11),2)];E=nmod_mat([[__import__('math').prod(int(V[j][0])for j in mon)%p for mon in mons]for V in branches],p);RR,rank=E.rref();assert rank==12;piv=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
basis=[mons[j]for j in piv];basis_path=Path('work/3481_first_form_table_basis.json')
if basis_path.exists():assert basis==json.loads(basis_path.read_text())['basis_monomials']
else:basis_path.write_text(json.dumps({'basis_monomials':basis,'chosen_prime':p,'base_evaluation_rank':12},indent=2)+'\n')
BM=[]
for V in branches:
 row=[]
 for mon in basis:
  co=one
  for j in mon:co=(co*V[j]).truncate(order)
  row.append(co)
 BM.append(row)
B0=nmod_mat([[int(c[0])for c in row]for row in BM],p).inv();INV=[[nmod_poly([int(B0[i,j])],p)for j in range(12)]for i in range(12)];prec=1
while prec<order:
 n=min(2*prec,order);BB=[[c.truncate(n)for c in row]for row in BM];BI=matmul(BB,INV,n);err=[[(one if i==j else zero)-BI[i][j]for j in range(12)]for i in range(12)];cor=matmul(INV,err,n);INV=[[(INV[i][j]+cor[i][j]).truncate(n)for j in range(12)]for i in range(12)];prec=n
assert all(c==(one if i==j else zero)for i,row in enumerate(matmul(BM,INV,order))for j,c in enumerate(row));print('POINT_EVALUATION_BASIS_INVERTED',basis,time.monotonic()-start_table,flush=True)
def fit(a):
 if not a:return{'num':[],'den':[1],'valid':True}
 fitn=order-16;r0=xp**fitn;r1=a.truncate(fitn);t0=zero;t1=one
 while r1 and r1.degree()>=fitn//2:q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 h=r1.gcd(t1);r1=r1//h;t1=t1//h
 if not t1[0]:return{'valid':False,'num':[],'den':[]}
 co=iv(int(t1[0]));r1*=co;t1*=co;return{'num':list(map(int,r1)),'den':list(map(int,t1)),'valid':not(a*t1-r1).truncate(order)}
matrices=[];bad=0;maxnum=0;maxden=0;Q=one;nonzero=0
for gen in range(11):
 target=[[(V[gen]*c).truncate(order)for c in row]for V,row in zip(branches,BM)];M=matmul(INV,target,order);fits=[[fit(c)for c in row]for row in M];matrices.append(fits)
 for row in fits:
  for c in row:
   bad+=not c['valid'];maxnum=max(maxnum,len(c['num'])-1);maxden=max(maxden,len(c['den'])-1)
   if c['num']:nonzero+=1
   if c['valid']:
    d=nmod_poly(c['den'],p);Q=Q*d//Q.gcd(d)
 print('TABLE_GENERATOR',gen,'bad',bad,'maxdegrees',maxnum,maxden,'LCMdeg',Q.degree(),time.monotonic()-start_table,flush=True)
report={'status':'GF_MULTIPLICATION_TABLE_PADE_PROTOTYPE_NOT_QQ_AS_PROOF','prime':p,'alpha':alpha,'beta':beta,'order':order,'basis_monomials':basis,'generator_matrices':matrices,'invalid_count':bad,'max_numerator_degree':maxnum,'max_denominator_degree':maxden,'common_denominator_degree':Q.degree(),'nonzero_entries':nonzero,'table_seconds':time.monotonic()-start_table,'total_seconds':time.monotonic()-st};Path('work/3481_first_form_table_'+str(p)+'_'+str(order)+'_'+str(alpha)+'_'+str(beta)+'.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('TABLE_PROTOTYPE_DONE',bad,maxnum,maxden,Q.degree(),time.monotonic()-start_table,flush=True)
