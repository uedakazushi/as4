exec(open('work/1080_simple_edge1_involution.py').read().split("CJ=TJ")[0])
n,p=s.symbols('n p');D0=(1-4*n)**2-8*n*p;E=1-6*n+8*n*n-4*n*p;vals={0:1/D0,1:1,6:2*n/D0,7:-s.Rational(1,2),9:2*n,10:s.Rational(1,2)-2*n,11:1-2*n,12:p,13:n};C=C.subs({var:vals.get(j,0)for j,var in enumerate(v)}).applyfunc(s.cancel);G=(C[6:,:6]*C[:6,:6].inv()).applyfunc(s.factor);print('GRAPH');print(G)
R=(Z*s.eye(12)[:,:6]+Z[:,6:]*G).applyfunc(s.factor)
for j in range(6):print('REL',j,[( 'abcd'[k//4]+'abcd'[k%4],str(R[k,j]))for k in range(16)if R[k,j]!=0])
