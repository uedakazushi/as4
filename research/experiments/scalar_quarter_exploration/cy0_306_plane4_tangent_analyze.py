exec(open('work/cy0_306_plane4_tangent.py').read().split("# At all special values")[0])
from functools import lru_cache
from sympy.polys.rings import ring
N=s.Matrix.vstack(*[(N.row(i)/s.gcd_list(list(N.row(i)))).applyfunc(s.cancel)for i in range(N.rows)])
piv=list(DomainMatrix.from_Matrix(N).convert_to(s.QQ_I.frac_field(x,y)).rref()[1]);det=s.factor(N[:,piv].det());print('KERNEL_PIVOT',piv,det,flush=True)
for x0,y0 in[(0,0),(0,1),(1,0),(1,1),(1,2),(2,1),(2,2)]:print('SPECIAL_DIM',(x0,y0),55-len(DomainMatrix.from_Matrix(M.subs({x:x0,y:y0})).convert_to(s.QQ_I).rref()[1]),flush=True)
zz=s.symbols('z:7');B=s.zeros(11)
for coef,(j,k)in zip(N.T*s.Matrix(zz),ij):B[j,k]=coef;B[k,j]=-coef
D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
@lru_cache(None)
def pf(ix):
 if not ix:return s.S.One
 return s.expand(sum((-1)**j*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True);print('SS_RANK',C[:5,:5].rank(),flush=True)
Path('work/306_plane4_tangent_C.json').write_text(json.dumps({'C':[[str(v)for v in C.row(i)]for i in range(11)],'H':list(map(str,H)),'kernel_pivot':piv,'kernel_minor':str(det)},indent=2)+'\n')
