from pathlib import Path
s=Path('work/4936_resonant_other_s_generic_finite_Koszul.py').read_text();anchor="print('OTHER_S_ORIGINAL_MODEL_READY',time.monotonic()-st,flush=True)";assert anchor in s
extra='''# Exact invariant coefficients after f=h*eta and generator weights(0,2,2,1).
us=S.Symbol('u');BU=GaussianMultivariateFunctionField(us);KU=IteratedQuadraticAlgebra(BU,2)
def descend_leaf(v):
 def dp(poly):
  d=poly.to_dict();assert all(int(e[0])%3==0 for e in d),('NONINVARIANT_LEAF',str(v));return BU.context.from_dict({(int(e[0])//3,):c for e,c in d.items()})
 return GaussianMultivariateFraction(BU,dp(v.real),dp(v.imag),dp(v.den))
def descend_K(v):return NativeQuadraticFraction(KU,descend_leaf(v.a),descend_leaf(v.b))
FU=IteratedQuadraticAlgebra(KU,descend_K(F.square/h**2))
def descend_F(v,power):return NativeQuadraticFraction(FU,descend_K(v.a*h**power),descend_K(v.b*h**(power+1)))
gw=[0,2,2,1];fw=[2,1,0,0,2,1]
WU=[descend_F(v,-sum(gw[j]for j in [i//64,(i//16)%4,(i//4)%4,i%4]))for i,v in enumerate(W)]
RU=[[descend_F(R[4*i+j][col],-gw[i]-gw[j]-fw[col])for col in range(6)]for i in range(4)for j in range(4)]
W,R,F=WU,RU,FU
print('PASS_EXACT_WHOLE_TENSOR_AND_RELATION_BASIS_U_DESCENT',time.monotonic()-st,flush=True)
'''
s=s.replace(anchor,anchor+'\n'+extra).replace('4936_resonant_other_s_generic_finite_Koszul_verified','4938_resonant_other_s_u_finite_Koszul_verified').replace("'closed_uniformity_proved':False","'closed_uniformity_proved':False,'parameter':'u=h^3','generator_weights':[0,2,2,1],'eta_definition':'f/h'");Path('work/4938_resonant_other_s_u_finite_Koszul.py').write_text(s)
