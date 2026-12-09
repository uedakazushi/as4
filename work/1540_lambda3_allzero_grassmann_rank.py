import sys,json,sympy as s,time
from pathlib import Path
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_grassmann import coordinate_data
D=build_model(False,'simple3_lambda3');v=D['symbols'];rec,BG,CM=coordinate_data(D);b=s.symbols('b:5');y=s.symbols('y:5');bv=[0,1,b[0],b[1],b[2],b[0]*b[2],b[1]*b[2],b[3],b[4],b[0]*b[4]-b[1]*b[3]];V=CM.inv()*s.Matrix([*bv,*y]);low={y[2]:-4*b[3]+2*b[4],y[4]:-b[0]*b[4]+b[1]*b[3]+4*b[3]-2*b[4]};V=V.subs(low,simultaneous=True).applyfunc(s.expand);assert [V[j]for j in(0,1,6)]==[0,0,0];variables=[*b,y[0],y[1],y[3]];R,*rv=ring(variables,s.QQ);vals=[R.from_expr(q)for q in V]
def evaluate(poly):
 out=R.zero
 for mon,co in poly.terms():
  term=R(co)
  for val,e in zip(vals,mon):
   if e:term*=val**e
  out+=term
 return out
C=[[evaluate(D['ring'].from_expr(q))for q in row]for row in D['matrix'].tolist()];X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];B=[[C[j][k]for k in Y]for j in X];N=[row[:3]for row in B[:3]];det=N[0][0]*(N[1][1]*N[2][2]-N[1][2]*N[2][1])-N[0][1]*(N[1][0]*N[2][2]-N[1][2]*N[2][0])+N[0][2]*(N[1][0]*N[2][1]-N[1][1]*N[2][0]);P=evaluate(D['pfaffian']);assert P==det or P==-det;adj=[[(-1)**(j+k)*(N[(k+1)%3][(j+1)%3]*N[(k+2)%3][(j+2)%3]-N[(k+1)%3][(j+2)%3]*N[(k+2)%3][(j+1)%3])for k in range(3)]for j in range(3)]
# Use direct complementary minors to avoid cyclic-index cofactor signs.
adj=[]
for j in range(3):
 row=[]
 for k in range(3):
  rr=[a for a in range(3)if a!=k];cc=[a for a in range(3)if a!=j];row.append((-1)**(j+k)*(N[rr[0]][cc[0]]*N[rr[1]][cc[1]]-N[rr[0]][cc[1]]*N[rr[1]][cc[0]]))
 adj.append(row)
assert all(sum((N[j][a]*adj[a][k]for a in range(3)),R.zero)==(det if j==k else R.zero)for j in range(3)for k in range(3));Q=[B[j+3][k+3]*det-sum((B[j+3][a]*adj[a][c]*B[c][k+3]for a in range(3)for c in range(3)),R.zero)for j in range(3)for k in range(3)];print('GRASSMANN_ALLZERO_P',s.factor(P.as_expr()),flush=True);factors=[]
for j,q in enumerate(Q):
 fac=s.factor(q.as_expr());print('ODD_RANK3_EQUATION',j,'TERMS',len(q),fac,flush=True);factors.append(str(fac))
start=time.monotonic();border=[evaluate(q)for q in D['bordered_generators']];print('FULL_BORDERED_READY','SECONDS',time.monotonic()-start,'TERMS',[len(q)for q in border],flush=True);Path('work/1540_lambda3_allzero_grassmann_rank_data.json').write_text(json.dumps({'scope':'Allzero-lowincompleteGrassmannoddchart;fiveQautomatic;rank3crossandfullborderednecessary;Pnonzero','variables':list(map(str,variables)),'values':{str(var):str(q)for var,q in zip(v,V)},'P':s.sstr(P.as_expr()),'odd_rank3':[s.sstr(q.as_expr())for q in Q],'odd_factored':factors,'bordered':[s.sstr(q.as_expr())for q in border]},indent=2)+'\n')
