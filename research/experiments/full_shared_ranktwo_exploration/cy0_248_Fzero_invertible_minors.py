import sys,pickle,sympy as s,itertools
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
mat,mins=pickle.load(open('work/cy0_248_Fzero_invertible_linear.pkl','rb'));lam,theta,g=s.symbols('lam theta g');K=FractionField([lam,theta,g]);mm=[[K.from_sympy(mat[i,j]) for j in range(3)] for i in range(mat.rows)];ld={'lam':lam,'theta':theta,'g':g};units=[lam,lam+1,theta,theta-lam,lam**2+theta,g,8*g-lam,8*g-lam-1];polys=[]
for rows in itertools.combinations(range(len(mm)),3):
 a,b,c=[mm[i] for i in rows];val=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);assert val.d.is_constant();f=core(s.sympify(str(val.n),locals=ld),units)
 if f!=0 and f not in polys:polys.append(f)
 print('MINOR',rows,[(ff if s.count_ops(ff)<100 else str(s.count_ops(ff))+'ops',e) for ff,e in s.factor_list(f)[1]],flush=True)
print('GCD',s.factor(s.polys.polytools.gcd_list(polys)),flush=True);pickle.dump((polys,units),open('work/cy0_248_Fzero_invertible_minors.pkl','wb'))
