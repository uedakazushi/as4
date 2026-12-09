from pathlib import Path
s=Path('work/4997_third_component_u_preparation.py').read_text()
old="EU=IteratedQuadraticAlgebra(KU,descend_K(Et.square))\ndef descend_E(v):return NativeQuadraticFraction(EU,descend_K(v.a),descend_K(v.b))"
new="""Hu=delta/h**2;Tnorm=Hu**2*(Hu+y)**2*(2*Hu**3-Hu**2*y+1)**2;qnorm=descend_K(Tnorm/h**4);u=KU(BU(us));ru=KU.generator;du=3-2*ru;cu=25-35*ru/2;elliptic_square=2*(4+2*ru)*u*(u*u+cu*u+du**3);assert descend_K(Et.square)==qnorm*qnorm*elliptic_square
EU=IteratedQuadraticAlgebra(KU,elliptic_square)
def descend_E(v):return NativeQuadraticFraction(EU,descend_K(v.a),qnorm*descend_K(v.b))"""
assert s.count(old)==1;s=s.replace(old,new).replace('4997_third_component','4999_third_component_elliptic').replace("print('PASS_THIRD_EXACT_U_MODEL_CACHED'","print('PASS_THIRD_ELLIPTIC_NORMALIZED_U_MODEL_CACHED'")
s=s.replace("text=inspect.getsource(template).replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)');", "text=inspect.getsource(template).replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)').replace('def add(a,b):',\"print('THIRD_POINT_CONSTRAINTS_READY',time.monotonic()-st,flush=True)\\n def add(a,b):\").replace('polys=list(wedge.values());',\"print('THIRD_POINT_WEDGES_READY',time.monotonic()-st,flush=True)\\n polys=list(wedge.values());\");")
Path('work/4999_third_component_elliptic_preparation.py').write_text(s)
