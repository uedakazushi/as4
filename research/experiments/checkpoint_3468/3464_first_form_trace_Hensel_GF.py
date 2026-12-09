from pathlib import Path
import sys,json,gzip,time,itertools,functools,sympy as s
from flint import nmod_poly,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();p=int(sys.argv[1])if len(sys.argv)>1 else 1009;order=int(sys.argv[2])if len(sys.argv)>2 else 64;tag='work/3464_first_form_trace_Hensel_'+str(p)+'_'+str(order);zero=nmod_poly([],p);one=nmod_poly([1],p);xp=nmod_poly([0,1],p);iv=lambda n:pow(n,-1,p);kroot=int(s.sqrt_mod(-5,p));r7=int(s.sqrt_mod(7,p));w=(-1+int(s.sqrt_mod(-3,p)))*iv(2)%p;omegas=[1,w,w*w%p];assert len(omegas)==3;x,y=s.symbols('x y',real=True);d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_zero');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y}).subs(y,0)for c in row]for row in rec['polynomial_kernel']]);NP=[]
for row in N.tolist():
 rr=[]
 for c in row:
  q=s.Poly(c,x,domain=s.QQ);rr.append(nmod_poly([int(q.nth(i).p)*iv(int(q.nth(i).q))%p for i in range(max(0,q.degree())+1)],p))
 NP.append(rr)
pairwhere={ij:i for i,ij in enumerate(PAIRS)};borders=[tuple(range(6))+t for t in itertools.combinations(range(6,12),2)]
def evaluate(values,prec):
 C=[[zero for j in range(12)]for i in range(12)]
 for row,(i,j)in enumerate(PAIRS):
  cc=sum((NP[row][k]*values[k]for k in range(12)if NP[row][k]),zero).truncate(prec);C[i][j]=cc;C[j][i]=-cc
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return one
  return sum(((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])).truncate(prec)*(-1 if j%2==0 else 1)for j in range(1,len(ix))),zero).truncate(prec)
 return [pf(ix)for ix in borders],pf
def initial(k,sg,omega):
 f=sg*r7*(3+4*k)*iv(178)%p;g=3*(-17+7*k)*iv(178)%p;return[z%p for z in[-6*f,omega*(29+9*k)*iv(89),-12*omega*f,omega*omega*(91-27*k)*iv(89),(-20+3*k)*iv(89),-2*omega*omega*f,-omega*omega*g,f,omega*g,-2*omega*f,-6*omega*omega*f,1]]
branches=[];basez=[]
for k,sg,omega in itertools.product([kroot,-kroot],[1,-1],omegas):
 base=initial(k,sg,omega);basez.append(base[10]);V=[nmod_poly([a],p)for a in base];F0,pf0=evaluate(V,1);assert not any(F0);J=nmod_mat(15,11,p)
 for row,ix in enumerate(borders):
  for i,j in itertools.combinations(ix,2):
   a,b=ix.index(i),ix.index(j);co=int(pf0(tuple(t for t in ix if t not in [i,j]))[0])*(-1 if(a+b+1)%2 else 1);nr=pairwhere[i,j]
   for col in range(11):J[row,col]+=co*int(NP[nr][col][0])
 RR,rank=J.transpose().rref();assert rank==11;selected=[];c=0
 for rr in range(rank):
  while not RR[rr,c]:c+=1
  selected.append(c);c+=1
 B=nmod_mat([[J[i,j]for j in range(11)]for i in selected],p).inv()
 for n in range(1,order):
  FV,_=evaluate(V,n+1);rhs=nmod_mat(11,1,[-int(FV[j][n])for j in selected],p);delta=B*rhs
  for row in range(15):assert(int(FV[row][n])+sum(int(J[row,j])*int(delta[j,0])for j in range(11)))%p==0,('HIGHER_ORDER_OBSTRUCTION',len(branches),n,row)
  for j in range(11):V[j][n]=delta[j,0]
 final,_=evaluate(V,order);assert not any(final);branches.append(V);print('HENSEL_BRANCH',len(branches),'order',order,time.monotonic()-st,flush=True)
assert len(set(basez))==12
f=[one]
for V in branches:
 z=V[10];out=[zero for _ in range(len(f)+1)]
 for i,c in enumerate(f):out[i]=(out[i]-c*z).truncate(order);out[i+1]=(out[i+1]+c).truncate(order)
 f=out
assert all(not f[i]for i in range(1,13,2));assert all(not c[j]for k,c in enumerate(f)for j in range(order)if(2*j+k)%6)
coords=[[zero for _ in range(12)]for j in range(12)]
for V in branches:
 z=V[10];q=[zero for _ in range(12)];q[11]=one
 for j in range(10,-1,-1):q[j]=(f[j+1]+z*q[j+1]).truncate(order)
 den=zero
 for c in reversed(q):den=(den*z+c).truncate(order)
 invden=den.inverse_series_trunc(order)
 for j in range(12):
  scale=V[j]
  for k,c in enumerate(q):coords[j][k]=(coords[j][k]+scale*c).truncate(order)
def pade(series):
 if not series:return{'num':[],'den':[1],'valid':True}
 fit=order-16;r0=xp**fit;r1=series.truncate(fit);t0=zero;t1=one
 while r1 and r1.degree()>=fit//2:
  q,rem=divmod(r0,r1);r0,r1=r1,rem;t0,t1=t1,t0-q*t1
 if not t1:return{'valid':False}
 g=r1.gcd(t1);r1=r1//g;t1=t1//g
 if not t1[0]:return{'valid':False}
 scale=iv(int(t1[0]));r1*=scale;t1*=scale;valid=not(series*t1-r1).truncate(order)
 return{'num':[int(c)for c in r1],'den':[int(c)for c in t1],'valid':valid}
fits_f=[pade(c)for c in f];fits_v=[[pade(c)for c in row]for row in coords];bad=sum(not c['valid']for c in fits_f)+sum(not c['valid']for row in fits_v for c in row);report={'status':'GF_TRACE_HENSEL_FAMILY_DISCOVERY_NOT_QQ_PROOF','prime':p,'order':order,'branch_count':12,'all15_original_borderPf_verified_to_order':True,'normalized_primitive_variable':'z=v10, v11=1','charpoly_even_in_z':True,'charpoly_weighted_mu6_invariant_weights_x2_z1':True,'charpoly_series':[[int(c)for c in f]for f in f],'trace_coordinate_series':[[[int(c)for c in q]for q in row]for row in coords],'charpoly_rational_coefficients':fits_f,'trace_coordinate_rational_coefficients':fits_v,'pade_invalid_count':bad,'max_numerator_degree':max(len(c.get('num',[]))-1 for c in fits_f+[c for row in fits_v for c in row]),'max_denominator_degree':max(len(c.get('den',[]))-1 for c in fits_f+[c for row in fits_v for c in row]),'seconds':time.monotonic()-st};Path(tag+'.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('HENSEL_ALL12_DONE','badPade',bad,'maxdegrees',report['max_numerator_degree'],report['max_denominator_degree'],time.monotonic()-st,flush=True)
