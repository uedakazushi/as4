from pathlib import Path
import json,time,itertools
import sympy as s
start=time.monotonic();d=json.loads(Path('work/2823_bivariate_weak_jets.json').read_text());mon=list(map(tuple,d['monomials']));n=d['maximum_total_degree'];series=d['coordinate_series'];ee,ff=s.symbols('ee ff');x,y=s.symbols('x y');one=s.Matrix([0,0,0,1]);zero=s.zeros(4,1)
def vec(co):return s.Matrix([s.Rational(c)for c in ['0']*(4-len(co))+co])
S=[{m:vec(c)for m,c in zip(mon,row)}for row in series];T={m:s.Matrix.hstack(S[8][m],S[9][m],one if m==(0,0)else zero)for m in mon};rows=next(rr for rr in itertools.combinations(range(4),3)if T[(0,0)].extract(rr,range(3)).det());inv=T[(0,0)].extract(rows,range(3)).inv();data=[]
def pade(cs):
 for total in range(7):
  for b in range(min(total,3)+1):
   a=total-b;nums=[m for m in mon if sum(m)<=a];dens=[m for m in mon if 0<sum(m)<=b];equations=[m for m in mon if sum(m)>a];M=s.Matrix([[cs.get((m[0]-j[0],m[1]-j[1]),0)if m[0]>=j[0]and m[1]>=j[1]else 0 for j in dens]for m in equations]);rhs=s.Matrix([-cs[m]for m in equations])
   if not dens:
    if any(rhs):continue
    sol=[]
   else:
    try:sol,parameters=M.gauss_jordan_solve(rhs)
    except ValueError:continue
    if parameters.rows:continue
   D={(0,0):s.Integer(1),**dict(zip(dens,sol))};A={m:sum(co*cs.get((m[0]-j[0],m[1]-j[1]),0)for j,co in D.items()if m[0]>=j[0]and m[1]>=j[1])for m in nums};expr=s.cancel(sum(c*ee**i*ff**j for(i,j),c in A.items())/sum(c*ee**i*ff**j for(i,j),c in D.items()));return s.factor(expr.subs({ee:x-1,ff:y-1}))
 return None
for i in range(8):
 coeff={};failed=None
 for m in mon:
  rhs=S[i][m]-sum((T[(m[0]-j[0],m[1]-j[1])]*co for j,co in coeff.items()if m[0]>=j[0]and m[1]>=j[1]),s.zeros(4,1));co=inv*rhs.extract(rows,[0])
  if T[(0,0)]*co!=rhs:failed=m;break
  coeff[m]=co
 if failed is not None:print('BIVARIATE_AFFINE_PLANE_FAILURE',i,failed,flush=True);data.append({'index':i,'failure_monomial':failed});continue
 recovered=[pade({m:co[j]for m,co in coeff.items()})for j in range(3)];print('RECOVERED_GLOBAL_PLANE',i,recovered,flush=True);data.append({'index':i,'coefficients':list(map(str,recovered))})
Path('work/2825_recovered_bivariate_plane.json').write_text(json.dumps({'status':'BIVARIATE_JET_DISCOVERY_ONLY','plane_data':data,'seconds':time.monotonic()-start},indent=2)+'\n')
