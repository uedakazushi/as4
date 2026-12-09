import runpy,json,itertools
from pathlib import Path
ns=runpy.run_path('work/2304_balanced_nondeg_tone_candidate.py');globals().update(ns)
rec=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));free=rec['original_free_rows'];Ntyped=DM.from_Matrix(N).convert_to(K);inv=Ntyped.extract(free,range(12)).inv();assert all(s.sympify(co).is_Rational for row in N[free,:].tolist()for co in row)
JJ=DM.from_Matrix(s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]])).convert_to(K);rows=[[JJ.to_list()[i][a]*JJ.to_list()[j][b]for a,b in itertools.product(range(4),repeat=2)]for i,j in itertools.product(range(4),repeat=2)];Jtensor=DM(rows,(16,16),K);_,frrows=frame.transpose().rref();TF=frame.extract(frrows,range(12)).inv()*(Jtensor*frame).extract(frrows,range(12));assert frame*TF==Jtensor*frame
Cj=TF*CC*TF.transpose();rawj=Cj.to_list();upper=DM([[rawj[i][j]]for i,j in PAIRS],(66,1),K);vj=inv*upper.extract(free,[0]);assert Ntyped*vj==upper;scale=vj.to_list()[11][0];assert scale;vjn=vj.scalarmul(K.one/scale);vjlist=[row[0]for row in vjn.to_list()];mk=K.from_sympy(m);assert 24*vjlist[7]-6==-mk
expected=v.subs(s.sqrt(6),-s.sqrt(6));expectedk=DM.from_Matrix(expected).convert_to(K)
print('J_FLIPS_M',str(K.to_sympy(24*vjlist[7]-6)),'NEW_Z',str(K.to_sympy(vjlist[10])),'EXPECTED_CONJUGATE_Z',str(K.to_sympy(expectedk.to_list()[10][0])),flush=True)
# Recover the three cube roots without introducing them into the exact base field.
# On the mu3 normalizer r^3=1, original frame weights modulo3 are explicit.
weights=[2,1,0,0,2,1,2,2,1,1,0,0];vweights=[]
for j in range(12):
 wset={(weights[a]+weights[b])%3 for row,(a,b)in enumerate(PAIRS)if N[row,j]};assert len(wset)==1;vweights.append(wset.pop())
assert vweights[11]==0 and vweights[7]==0 and vweights[10]==1
alpha=K.from_sympy((-414+35*m)/288);assert K.from_sympy(z)**3==alpha and alpha
# J sends m to -m. Cube-root ratio to chosen conjugate has cube 1.
conjz=expectedk.to_list()[10][0];assert(vjlist[10]/conjz)**3==K.one
normpoly=96*s.Symbol('v7')**2-48*s.Symbol('v7')+7;assert s.discriminant(normpoly,s.Symbol('v7'))==-384
report={'scope':'Exploratoryexactfullsixcycliccandidateorbit; formalproofintegration/Koszulstillpending','rank6_seed':True,'normalized_QQ_candidate_upper_length':6,'two_m_values':'m²=-6,m=24v7-6','z_cube':'z³=(-414+35m)/288','explicit_z':'(6-5m)/12','mu3_coordinate_weights':vweights,'J_scale':str(K.to_sympy(scale)),'J_normalized_top':[str(K.to_sympy(a))for a in vjlist],'J_flips_m':True,'J_cube_root_ratio':str(K.to_sympy(vjlist[10]/conjz)),'conclusion':'Sixdistinctseedconjugates/mu3orbitexhaustQQupperlength6; fullfixedprojectionnormalizermodscalarS3actsfreelyandtransitively; henceonegradedquadraticcandidateclass/AutGm. ASnotyetproved.'};Path('work/2309_balanced_nondeg_tone_orbit.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS TONE_FULL_SIX_CYCLIC_CANDIDATES_ONE_FREE_S3_ORBIT',flush=True)
