from pathlib import Path
import sys,json,time,itertools,functools,types,gzip,inspect
import sympy as sp
sys.path.insert(0,'code')
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_fzero_uniform_Koszul import point_quadratic
st=time.monotonic();us,ts=sp.symbols('u t');K=GaussianMultivariateFunctionField(us,ts);U,TT=K(us),K(ts);SS=(TT*TT-2*TT-1)/(TT*TT+1);RR=(1-2*TT-TT*TT)/(TT*TT+1);assert SS*SS+RR*RR==2;V=-(SS*SS+2*(U-1)*SS+4*U+1)/(SS*SS-3)
D=U*U-4*U*V-6*U+3*V*V+2*V;alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1
assert b*b-alpha*alpha*T==16*(U-1)**2*D
eta=(U-1)+SS*(V+1);assert eta*eta==D;z=(-b+4*(U-1)*eta)/alpha**2;assert z==(2-SS*SS)/(SS*SS);F=K;r=RR/SS;assert r*r==z;UU,VV=F(U),F(V)
cc=-(16*UU*UU-10*UU*VV+VV*VV+6*UU-1+(8*UU*UU-10*UU*VV+3*VV*VV+6*UU-4*VV+1)*F(z))/(8*UU*(UU-1));ii=F(K(sp.I));print('FIELD_TOWER_READY',time.monotonic()-st,flush=True)
m=construct_homogeneous_candidate_model('.');ctx,S,C,f,I,H,y,x,M,red,zero,one=[m[k]for k in ['ctx','S','C','f','I','H','y','x','M','red','zero','one']]
ss=[[zero]*6 for _ in range(16)];kk=[[zero]*6 for _ in range(16)]
for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2)]]):
 for at,v in entries:ss[at][n]=v
for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=one;kk[4*b+a][n]=-one
gw=[0,5,2,1];fw=[5,1,0,3,2,4]
@functools.cache
def mon(k,m,c,rp):return UU**k*VV**m*cc**c*r**rp
@functools.cache
def rational(num,den):return F(num)/den

def convert(poly,shift):
 poly=poly.compose(one,C,f,I,H,y);out=F.zero
 for ex,co in poly.to_dict().items():
  assert not ex[0];he=int(ex[1]+ex[2]-ex[3]+ex[4]-2*ex[5]+shift);assert he%3==0
  out+=rational(int(co.numerator),int(co.denominator))*mon(he//3,int(ex[5]),int(ex[1]),int(ex[2]))
 return out
R=[]
for row in range(16):
 a,b=divmod(row,4);out=[]
 for k in range(6):
  re=red(sum((ss[row][j]*M[j][k]for j in range(6)),zero));im=red(sum((kk[row][j]*M[j+6][k]for j in range(6)),zero));shift=3-fw[k]-gw[a]-gw[b]
  out.append(convert(re,shift)+ii*convert(im,shift))
 R.append(out)
print('SCALED_ORIGINAL_6_RELATIONS_READY',time.monotonic()-st,flush=True)
W=[]
for row,col in itertools.product(range(16),repeat=2):
 re=zero;im=zero
 for i,j in itertools.product(range(6),repeat=2):
  re+=ss[row][i]*M[i][j]*ss[col][j]-kk[row][i]*M[i+6][j+6]*kk[col][j]
  im+=ss[row][i]*M[i][j+6]*kk[col][j]+kk[row][i]*M[i+6][j]*ss[col][j]
 a,b=divmod(row,4);c,e=divmod(col,4);shift=3-gw[a]-gw[b]-gw[c]-gw[e]
 W.append(convert(red(re),shift)+ii*convert(red(im),shift))
print('SCALED_ORIGINAL_256_TENSOR_READY',time.monotonic()-st,flush=True)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
cache={'u_v_discriminant':encode(D),'r_square':encode(z),'scaled_relations':[[encode(v)for v in row]for row in R],'scaled_tensor':[encode(v)for v in W],'source_model':'freshglobalN/SS/LC; H³P(H)^4W, LCfirst6H^(3-fw-gw)'}
with gzip.GzipFile('work/5434_rational_surface_scaled_cache.json.gz','wb',mtime=0)as fp:fp.write((json.dumps(cache,separators=(',',':'))+'\n').encode())
CSS=[[F.zero for _ in range(6)]for _ in range(6)]
for i,j in itertools.combinations(range(6),2):
 CSS[i][j]=convert(M[i][j],3-fw[i]-fw[j]);CSS[j][i]=-CSS[i][j]
@functools.cache
def pf(ix):
 if not ix:return F.one
 return sum(((-1)**(j+1)*CSS[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
PPP=pf(tuple(range(6)));assert PPP
CI=[[F.zero for _ in range(6)]for _ in range(6)]
for i,j in itertools.combinations(range(6),2):
 CI[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))/PPP;CI[j][i]=-CI[i][j]
assert all(sum((CSS[i][k]*CI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i,j in itertools.product(range(6),repeat=2))
R=[[sum((R[row][k]*CI[k][j]for k in range(6)),F.zero)for j in range(6)]for row in range(16)]
print('SYMPLECTIC_RELATION_FRAME_NORMALIZED',time.monotonic()-st,flush=True)
g=dict(point_quadratic.__globals__);g['NativeQuadraticFunctionField']=IteratedQuadraticAlgebra;g['F_U']=F(U);g['time']=time;g['st']=st
source=inspect.getsource(point_quadratic).replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,F_U,F(S.I),z];um=[z,F_U,-F(S.I),z]')
source=source.replace('left=null(list(map(list,zip(*mu))),6,F);assert len(left)==3',"left=null(list(map(list,zip(*mu))),6,F);assert len(left)==3;print('POINT_LEFT_NULL_READY',time.monotonic()-st,flush=True)").replace('rr=next(row for row in constraints if row[3-chart]);rho=-rr[chart]/rr[3-chart]',"rr=next(row for row in constraints if row[3-chart]);rho=-rr[chart]/rr[3-chart];print('POINT_RHO_READY',time.monotonic()-st,flush=True)").replace('polys=list(wedge.values());mons=',"print('POINT_MINORS_READY',time.monotonic()-st,flush=True);polys=list(wedge.values());mons=").replace('disc=b*b-4*c;Q=',"print('POINT_LINE_QUAD_READY',time.monotonic()-st,flush=True);disc=b*b-4*c;Q=");exec(source,g);point=g['point_quadratic']
for chart in [0,3]:
 try:
  Q,psi,up,um=point(F,R,chart);print('GENERIC_POINT_CHART_PASS',chart,'extra_extension',Q is not F,time.monotonic()-st,flush=True);break
 except Exception as ex:
  import traceback;traceback.print_exc()
else:raise AssertionError('NO_POINT_CHART')
report={'status':'PASS_UNIVERSAL_SUNIT_GENERIC_SCALED_SOURCE_AND_POINT_CHART','chart':chart,'extra_point_quadratic_extension':Q is not F,'point_square':encode(Q.square)if Q is not F else None,'point':list(map(encode,psi)),'up':list(map(encode,up)),'um':list(map(encode,um)),'seconds':time.monotonic()-st};Path('work/5434_rational_surface_generic_point.json').write_text(json.dumps(report,indent=2)+'\n');print('UNIVERSAL_POINT_COMPLETE',time.monotonic()-st,flush=True)
