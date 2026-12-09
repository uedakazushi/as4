import sys,pickle,sympy as s,itertools
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField,Fraction,quotient
D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;mon=[(2,0),(1,1),(1,0),(0,2),(0,1),(0,0)];es=[e.subs(g,0) for e in nums if e.subs(g,0)!=0];mat=s.Matrix([[s.Poly(e,aa,w).coeff_monomial(aa**a*w**b) for a,b in mon] for e in es]);K=FractionField([lam,theta]);data={i:{j:K.from_sympy(mat[i,j]) for j in range(6) if mat[i,j]!=0} for i in range(5)};coord,free,pivots=quotient(data,6,K);print('FREE',free,flush=True);assert len(free)==1;up=[K.from_sympy(v).n for v in [lam,lam+1,theta,theta-lam,lam**2+theta]]
def stripunits(value):
 if not value:return value
 n,d=value.n,value.d
 for u in up:
  while not (co:=n.gcd(u)).is_constant():n=n//co
  while not (co:=d.gcd(u)).is_constant():d=d//co
 return Fraction(K,n,d)
rows=[[data[i][j] for j in pivots] for i in range(5)];det=K.one
for col in range(5):
 ii=min((i for i in range(col,5) if rows[i][col]),key=lambda i:len(str(rows[i][col].n))+len(str(rows[i][col].d)));rows[ii],rows[col]=rows[col],rows[ii];val=rows[col][col];det=stripunits(det*val);rows[col]=[v/val for v in rows[col]]
 for i in range(col+1,5):
  val=rows[i][col]
  if val:rows[i]=[a-val*b for a,b in zip(rows[i],rows[col])]
 print('PIVOT',col,flush=True)
co=[det*coord[i].get(0,K.zero) for i in range(6)];ld={'lam':lam,'theta':theta};polys=[]
for name,val in [('aa_square',co[0]*co[5]-co[2]*co[2]),('w_square',co[3]*co[5]-co[4]*co[4]),('aa_w',co[1]*co[5]-co[2]*co[4])]:
 val=stripunits(val);assert val.d.is_constant();poly=s.factor(s.sympify(str(val.n),locals=ld));polys.append(poly);print('NECESSARY',name,poly,flush=True)
sat=s.symbols('sat');GB=s.groebner(polys+[sat*lam*(lam+1)*theta*(theta-lam)*(lam**2+theta)-1],sat,theta,lam,order='grevlex');print('GB',list(GB),flush=True);pickle.dump((mat,mon,[str(v) for v in co],polys,list(GB)),open('work/cy0_248_Fzero_gzero_minors.pkl','wb'))
