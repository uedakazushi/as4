exec(open('work/cy0_371_transform.py').read().split("print('DIRECTION_FLAG")[0])
X=s.Symbol('X')
assert space(V(-1,t,u,v,x,y),V(-1,t,u,v,x+X*(v-t),y-X*u),{b:b+X*(c-d)})==1
assert space(V(-1,t,u,v,x,y),V(-1,t,u,v,x+y*(v-t)/u,0),{b:b+y*(c-d)/u})==1
assert space(V(-1,t,0,v,x,y),V(-1,t,0,v,0,y),{b:b-x*(c-d)/(v-t)})==1
# k=1 of the E family restricts to the already excluded D0 plane net.
p0=s.Symbol('p0');P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in V(1,1,0,p0,1,0)]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,c*c]));T=s.Matrix([[0,0,1,p0,1],[1,0,0,0,0],[0,0,1,1,0]]);assert Q*T==P and T[:,[4,0,2]].det()==1
print('K_MINUS_ONE_ALL_CASES_REDUCED_TO_B_C_N_P_Q_J_K_AND_E_K1_TO_D0_PASS')
