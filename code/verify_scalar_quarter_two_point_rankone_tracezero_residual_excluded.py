"""All rank-six candidates of the two residual traceless rank-one projections are excluded."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_rankone_tracezero_residual_excluded'
a,b,c,d=Y;U0=[a*b,a*d,b*b-a*a,b*c,b*d-a*c]
data=reconstruct(U0+[c*d+a*a]);v=data['symbols'];delta=v[0]-2*v[11]
targets=[v[10],v[5],v[7]-v[9],v[6]+v[9],v[3]+2*v[9],2*v[1]-v[4]-2*v[8],v[4]**2+4*v[8]**2,delta**2+4*v[9]**2]
necessity=necessary_chart(data,{},targets,'residual_square_necessity',SLUG,'RANKONE_TRACEZERO_SQUARE_NECESSITY_PASS',timeout=90)
plane={v[10]:0,v[5]:0,v[7]:v[9],v[6]:-v[9],v[3]:-2*v[9],v[1]:v[4]/2+v[8]}
assert s.expand(data['SS_Pfaffian'].subs(plane,simultaneous=True)-delta*v[4]*v[8])==0
z,t=s.symbols('z t',real=True);branches=[]
for alpha,beta in product([1,-1],repeat=2):
 vals={8:1,4:alpha*2*s.I,1:1+alpha*s.I,9:z,7:z,6:-z,3:-2*z,11:t,0:2*t+beta*2*s.I*z};C=s.zeros(12)
 for co,(j,k) in zip(data['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
 assert s.expand(data['SS_Pfaffian'].subs(dict(zip(v,[vals.get(j,0) for j in range(12)])),simultaneous=True)+4*alpha*beta*z)==0
 square=s.zeros(6,1);square[0]=beta*2*s.I;square[2]=-1
 assert (C[6:,:6]*C[:6,:6].inv(method='DM')*square).applyfunc(s.cancel)==s.zeros(6,1)
 assert (data['frame'][:,:6]*square-s.kronecker_product(s.Matrix([1,beta*s.I,0,0]),s.Matrix([1,beta*s.I,0,0]))).applyfunc(s.expand)==s.zeros(16,1)
 branches.append({'alpha':alpha,'beta':beta,'parameters':'z!=0,t arbitrary','actual_square':f'(a+({beta})i*b)^2'})
mixed=reconstruct(U0+[c*d+a*c]);unit=necessary_chart(mixed,{},[],'residual_mixed_unit',SLUG,'RANKONE_TRACEZERO_MIXED_UNIT_PASS',unit=True,timeout=90)
report={'status':'PASS','scope':'Entire fixed scalar +/-i,c0 projection orbitsU0+<cd+a²> andU0+<cd+ac>,U0=<ab,ad,b²-a²,bc,bd-ac>.','residual_square_necessity':necessity,'SS_on_necessary_plane':'(v0-2v11)*v4*v8','all_four_branches':branches,'residual_mixed_unit':unit,'conclusion':'BothentirefixedprojectionorbitshaveNOAS4objects.Noextradomain/noetherianassumptions.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Geometricclaimthatthesetwomodelspluscdcoveralltracelessqisnotyetprovedhere;tracefulq/otherKronecker/globalclassificationremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS BOTH_FULL_TRACEZERO_RESIDUAL_PROJECTIONS_EXCLUDED',flush=True)
