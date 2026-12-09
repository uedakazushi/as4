exec(open('work/1119_lambda2_maincurve_normal_planes.py').read().split('for basepoint in')[0])
planes=[s.Matrix([[0,0],[1,0],[0,1],[1,1]]),s.Matrix([[1,0],[0,0],[0,1],[-s.Rational(3,2),0]]),s.Matrix([[1,0],[0,1],[0,0],[-s.Rational(1,2),2]])]
for j,P in enumerate(planes):
 LV=s.kronecker_product(P,s.eye(4));VL=s.kronecker_product(s.eye(4),P);print(j,'LEFT',s.Matrix.hstack(R,LV).rank(),'RIGHT',s.Matrix.hstack(R,VL).rank(),'BOTH',s.Matrix.hstack(R,LV,VL).rank(),flush=True)
