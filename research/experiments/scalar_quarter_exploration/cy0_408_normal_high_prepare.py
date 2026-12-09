import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');sys.path.insert(0,'work')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
from gaussian_unit_kernel import gaussian_unit_kernel
from rect_minor import rect_minor,ordered_det
a,b,c,d=Y;tag=sys.argv[1];idx={'normal':0,'contains':1,'general':2}[tag];rec=json.load(open('work/406_reduced_low_core.json'))['families'][idx];co=s.symbols('z0:19');N=s.Matrix(rec['N']);part=s.Matrix(rec['part']);sol=part+N.T*s.Matrix(co)
if tag=='normal':
 ch={co[11]:0,co[12]:-512-512*s.I,co[14]:512+512*s.I,co[15]:0};poly=s.sympify(rec['Schur'][0]).subs(ch,simultaneous=True);# Leave the remaining quadratic Schur equation unused.
elif tag=='contains':
 ch={co[12]:0,co[14]:0,co[15]:0,co[17]:0,co[18]:0};poly=s.sympify(rec['Schur'][3]).subs(ch,simultaneous=True);ch[co[16]]=s.solve(poly,co[16])[0]
else:
 ch={co[11]:0,co[12]:0,co[14]:512+512*s.I,co[17]:-512-512*s.I,co[18]:-co[15]};poly=s.sympify(rec['Schur'][3]).subs(ch,simultaneous=True);ch[co[13]]=s.solve(poly,co[13])[0]
sol=[s.expand(v.subs(ch,simultaneous=True))for v in sol];G1=s.expand(s.sympify(rec['G1']).subs(ch,simultaneous=True));G2=s.expand(s.sympify(rec['G2']).subs(ch,simultaneous=True));print('BINARY_G',G1,G2,flush=True)
ff=s.symbols('f0:18');mon=[a*a,a*c,a*d,c*c,c*d,d*d];F=[sum(v*m for v,m in zip(ff[6*j:6*j+6],mon))for j in range(3)];U=[b*a+F[0],b*c+F[1],b*d+F[2],G1,G2];Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5);A[1,3]=A[2,4]=1;A[3,1]=A[4,2]=-1;O0=s.zeros(4)
if tag=='normal':O0[2,3]=1;O0[3,2]=-1
elif tag=='contains':O0[0,2]=1;O0[2,0]=-1
else:O0[0,3]=O0[2,3]=1;O0[3,0]=O0[3,2]=-1
O=[O0]
for j in range(1,5):
 B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
 for cc in [0,2,3]:T[1,cc]=B[1,cc];T[cc,1]=-B[1,cc]
 for ix,(rr,cc)in enumerate(combinations([0,2,3],2)):T[rr,cc]=sol[12+3*(j-1)+ix];T[cc,rr]=-sol[12+3*(j-1)+ix]
 O.append(T)
C=s.zeros(11)
for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-A[j,k]
for j in range(5):
 for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
for val,(j,k)in zip(sol[24:],combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
Z=s.Matrix.hstack(*map(tensor_quad,U),*K);w0=s.zeros(256,1)
for j,k in combinations(range(11),2):w0+=C[j,k]*(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]))
f=cyclic(w0,s.I).applyfunc(s.expand);rows=[j for j,word in enumerate(WORDS)if all(ch!=1 for ch in word)];low=[j for j in range(256)if j not in rows];assert f[low,:]==s.zeros(175,1);high=f[rows,:];M=high.jacobian(ff);const=high.subs(dict.fromkeys(ff,0));R=M.row_join(const).applyfunc(s.expand);pars=[v for v in co if v not in ch];print('HIGH_MATRIX',R.shape,'PARAMS',len(pars),flush=True);dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(R).convert_to(dom).to_list();cols=list(range(18));steps=[]
while mat and cols:
 rn=[sum(bool(v)for v in row[:-1])for row in mat];cn=[sum(bool(row[j])for row in mat)for j in range(len(cols))];choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(len(mat))for j in range(len(cols))if mat[i][j]and mat[i][j].is_ground]
 if not choices:break
 _,ii,jj=min(choices);mat[0],mat[ii]=mat[ii],mat[0]
 for row in mat:row[0],row[jj]=row[jj],row[0]
 cols[0],cols[jj]=cols[jj],cols[0];piv=mat[0][0];inv=dom.exquo(dom.one,piv);top=mat[0];steps.append((cols[0],piv,list(cols[1:]),list(top[1:])));mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,len(cols)+1)]for i in range(1,len(mat))];cols=cols[1:]
print('AFFINE_UNIT_PIVOTS',len(steps),'REMAINING_F',cols,flush=True);Fsol=[s.Symbol('F'+str(j))for j in range(18)]
for col,piv,tail,values in reversed(steps):Fsol[col]=s.expand(-(sum((dom.to_sympy(v)*Fsol[j]for v,j in zip(values[:-1],tail)),s.S.Zero)+dom.to_sympy(values[-1]))/dom.to_sympy(piv))
compat=[s.expand(sum((dom.to_sympy(v)*Fsol[j]for v,j in zip(row[:-1],cols)),s.S.Zero)+dom.to_sympy(row[-1]))for row in mat];compat=[v for v in compat if v!=0];print('COMPATIBILITY_COUNT',len(compat),flush=True);print('F1a2',Fsol[6],'F2a2',Fsol[12],flush=True)
Path('work/408_'+tag+'_affine_high.json').write_text(json.dumps({'tag':tag,'parameters':list(map(str,pars)),'G1':str(G1),'G2':str(G2),'F':list(map(str,Fsol)),'compatibility':list(map(str,compat)),'remaining_F':cols},indent=2)+'\n')
