from pathlib import Path
import json,time,itertools
import sympy as s
start=time.monotonic();d=json.loads(Path('work/2815_weak_candidate_jets.json').read_text());case=next(c for c in d['cases']if c['mode']=='zero');assert case['obstruction_order']is None;series=case['coordinate_series'];n=case['verified_order'];x=s.Symbol('x');eps=s.Symbol('eps')
def vec(co):return s.Matrix([s.Rational(c)for c in ['0']*(4-len(co))+co])
S=[[vec(c)for c in row]for row in series];T=[s.Matrix.hstack(S[8][k],S[9][k],s.Matrix([0,0,0,int(k==0)]))for k in range(n+1)];rows=next(rr for rr in itertools.combinations(range(4),3)if T[0].extract(rr,range(3)).det());inv=T[0].extract(rows,range(3)).inv();data=[]
def pade(cs):
 for total in range(n):
  for b in range(total+1):
   a=total-b;mat=[];rhs=[]
   for k in range(a+1,n+1):mat.append([cs[k-j]if k>=j else 0 for j in range(1,b+1)]);rhs.append(-cs[k])
   if b:
    try:sol,params=s.Matrix(mat).gauss_jordan_solve(s.Matrix(rhs))
    except ValueError:continue
    if params.rows:sol=sol.subs({z:0 for z in params})
    den=[s.Integer(1)]+list(sol)
   else:
    if any(rhs):continue
    den=[s.Integer(1)]
   num=[sum(den[j]*cs[k-j]for j in range(min(k,b)+1))for k in range(a+1)];expr=s.cancel(sum(c*eps**j for j,c in enumerate(num))/sum(c*eps**j for j,c in enumerate(den)))
   return s.factor(expr.subs(eps,x-1))
 return None
for i in range(8):
 coeff=[];failure=None
 for k in range(n+1):
  rhs=S[i][k]-sum((T[k-j]*coeff[j]for j in range(k)),s.zeros(4,1));co=inv*rhs.extract(rows,[0])
  if T[0]*co!=rhs:failure=k;break
  coeff.append(co)
 if failure is not None:print('PLANE_VARIATION_FAIL',i,failure,flush=True);data.append({'index':i,'failure_order':failure});continue
 recovered=[pade([co[j]for co in coeff])for j in range(3)];print('RECOVERED_PLANE',i,recovered,flush=True);data.append({'index':i,'coefficients':list(map(str,recovered)),'series':[[str(co[j])for co in coeff]for j in range(3)]})
Path('work/2816_recovered_weak_plane.json').write_text(json.dumps({'status':'FINITE_JET_PADE_PLANE_DISCOVERY_NOT_PROOF','plane_data':data,'verified_jet_order':n,'seconds':time.monotonic()-start},indent=2)+'\n');print('WEAK_PLANE_DISCOVERY_FINISHED',time.monotonic()-start,flush=True)
