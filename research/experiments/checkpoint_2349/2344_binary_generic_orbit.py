import runpy,json
from pathlib import Path
ns=runpy.run_path('work/2342_binary_tower_pfaffian_check.py');globals().update(ns)
mr=json.load(open('work/2333_binary_t_involution.json'));M=[[s.sympify(c,locals={'t':t})for c in row]for row in mr['full_matrix']];Zinv=(Z**2)*K(F.one/f);assert Z*Zinv==K.one;v=[co*Zinv for co in u];assert 3*v[1]+2*v[8]==K.one
jv=[-sum((v[j]*K(B(co))for j,co in enumerate(row)if co),K.zero)for row in M];assert 3*jv[1]+2*jv[8]==K.one;assert jv[9]==K(mu);assert -jv[1]+2*jv[8]==K(-r)
gc=-sum((u[j]*K(B(co))for j,co in enumerate(M[11])if co),K.zero);assert not gc.co[1]and not gc.co[2];g=gc.co[0];assert g**3==f*f.conjugate();Zp=K(g)*Zinv;assert Zp**3==K(f.conjugate());Zpinv=Z*K(F.one/g);assert Zp*Zpinv==K.one
vv=[K.zero]*12
for j in [0,4,7]:vv[j]=Zp*K(function('v'+str(j),old['v'+str(j)]).conjugate())
for j in [3,5,6,10]:vv[j]=Zpinv*K(function('v'+str(j)+'Z',new['v'+str(j)+'Z']).conjugate())
vv[1]=K((F.one+r)/4);vv[2]=K(lambdaF);vv[8]=K((F.one-3*r)/8);vv[9]=K(mu);vv[11]=Zp
for j in range(12):assert vv[j]==jv[j],j
print('ORIGINAL_FULL_J_COVARIANCE_OF_CONSTRUCTED_GENERIC_FAMILY_PASS',flush=True)
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in enumerate(PAIRS):
 for col,expr in enumerate(N[row]):
  for (e,),co in s.Poly(expr,t,domain=s.QQ).terms():
   if co:assert(vc[col]+3*e-fw[i]-fw[j])%6==0,(row,col,e)
print('ALL_PARAMETER_FULL_MU6_FRAME_COVARIANCE_AND_T_FLIP_PASS',flush=True)
report={'status':'PASS','scope':'FULL ISOMORPHISM WITHIN CONSTRUCTED GENERIC FAMILY ONLY; ambient candidate completeness NOTproved','J':'mu fixed,r->-r,Z->g/Z;g³=f*fconjugate;all12coordinateidentitiesoriginalNverified','mu3':'Z->zeta*Z,mu/r fixed;exactC3weights;free3roots','t_flip':'(t,eta,mu)->(-t,-eta,-mu),r fixed,Z->epsilon4Z;alloriginalkernelmu6weightschecked','generic_family_orbits':'ExactlytwoS3orbitsperfixedgenericprojection,oneforeachtwoindependentmuvalues;freeS3order6;Aut_gr=Gm iforiginalE4line1(recoveredbygenericASargument)','parameter_curve':'T=t²,Y=t*eta;Y²=T*(T-4)*(4T-7). Genericpairwiseisomorphiciff(T,Y)equal,withinconstructedfamily.'};Path('work/2344_binary_generic_orbit.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS GENERIC_CONSTRUCTED_FAMILY_FULL_ORBITS_ELLIPTIC_CURVE',flush=True)
