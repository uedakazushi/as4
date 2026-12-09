"""Second-order original Pfaffian lifting at a proved B point; local only."""
from pathlib import Path
ns={};exec(Path('work/2710_projection_tangent_at_known_AS.py').read_text().split('records=[]')[0],ns);globals().update(ns)
from flint import fmpq_poly,fmpq
name='B';uu=s.Matrix(points[name]);C=s.zeros(12)
for value,(a,b)in zip(special*uu,PAIRS):C[a,b]=value;C[b,a]=-value
@lru_cache(None)
def pf0(ix):
 if not ix:return s.Integer(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0],ix[j]]*pf0(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),s.Integer(0))
derivatives=s.Matrix.hstack(special,N.diff(x).subs({x:0,y:ys})*uu,N.diff(y).subs({x:0,y:ys})*uu);indices=[tuple(range(6))+pair for pair in itertools.combinations(range(6,12),2)];J=[]
for ix in indices:
 row=s.zeros(1,14)
 for j in range(8):
  for k in range(j+1,8):row+=(-1)**(j+k+1)*pf0(tuple(ix[t]for t in range(8)if t not in[j,k]))*derivatives[PAIRS.index((ix[j],ix[k])),:]
 J.append(list(row))
J=s.Matrix(J);JM=J[:,:12].col_join(s.Matrix([[int(k==11)for k in range(12)]]));rows=list(JM.T.rref()[1]);assert len(rows)==12;inverse=JM[rows,:].inv();Nx=N.diff(x).subs({x:0,y:ys});Ny=N.diff(y).subs({x:0,y:ys});Nxx=N.diff(x,2).subs({x:0,y:ys});Nxy=N.diff(x,y).subs({x:0,y:ys});Nyy=N.diff(y,2).subs({x:0,y:ys});records=[]
for slope in [0,1,-1]:
 b=(-(J[:,12]+slope*J[:,13])).col_join(s.zeros(1,1));u1=inverse*b[rows,:];assert JM*u1==b
 c0=special*uu;c1=special*u1+(Nx+slope*Ny)*uu;c2=(Nx+slope*Ny)*u1+(Nxx+2*slope*Nxy+slope*slope*Nyy)*uu/2;Cp=[[fmpq_poly([])for j in range(12)]for i in range(12)]
 for j,(a,b0)in enumerate(PAIRS):
  Cp[a][b0]=fmpq_poly([fmpq(str(v[j]))for v in [c0,c1,c2]]);Cp[b0][a]=-Cp[a][b0]
 @lru_cache(None)
 def pf(ix):
  if not ix:return fmpq_poly([1])
  return sum(((-1 if j%2==0 else 1)*(Cp[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])).truncate(3)for j in range(1,len(ix))),fmpq_poly([])).truncate(3)
 raw=s.Matrix([s.Rational(str(pf(ix)[2]))for ix in indices]);b2=(-raw).col_join(s.zeros(1,1));u2=inverse*b2[rows,:];res=JM*u2-b2;records.append({'slope':slope,'u1':list(map(str,u1)),'u2':list(map(str,u2)),'second_order_original_residual':list(map(str,res))});print('ORIGINAL_SECOND_ORDER_LIFT',slope,'exists',res==s.zeros(16,1),'nonzero_residuals',[(i,str(v))for i,v in enumerate(res)if v],flush=True)
Path('work/2715_second_order_coordinates.json').write_text(json.dumps({'status':'EXACT_LOCAL_SECOND_ORDER_TEST_ONLY_NOT_GLOBAL','x0':0,'y0':str(ys),'point':'B_r=-1','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
