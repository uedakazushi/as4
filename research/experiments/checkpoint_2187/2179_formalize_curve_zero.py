from pathlib import Path
old=Path('code/verify_scalar_quarter_two_point_unbalanced_double_main_ab_complete.py').read_text();old=old[:old.index("report={'status'")]
old=old.replace('main_ab_complete','curve_zero_complete').replace('main_ab_filtration','curve_zero_filtration').replace('main-ab projection','curve-zero projection').replace('c*c+d*d+a*b','c*c+d*d+a*c').replace('DOUBLE_MAIN_AB','DOUBLE_CURVE_ZERO').replace('z_one_six_points','z_one_four_points').replace('SIX_POINTS','FOUR_POINTS')
start=old.index('targets=[');end=old.index('\nnecessary=',start);old=old[:start]+"targets=[v[9],v[0]+24,v[6]-9,v[10]-3,v[1]+v[3],v[3]**2-9,v[4]**2-9,3*v[8]+5*v[3]*v[4],3*v[7]+v[3]*v[4],3*v[5]+v[3]*v[4],3*v[2]-4*v[3]*v[4]]"+old[end:]
start=old.index('values={');end=old.index(';C=s.zeros',start);old=old[:start]+"values={0:-24,1:-3,2:12,3:3,4:3,5:-3,6:9,7:-3,8:-15,10:3,11:1}"+old[end:]
start=old.index('integer_graph=s.Matrix(');end=old.index(';assert T.extract',start);old=old[:start]+"integer_graph=s.Matrix([[2,0,-6,4,0,2],[1,1,0,1,3,1],[-3,1,6,-7,1,-1],[-3,-1,0,-3,-3,-3],[3,-3,-6,7,-3,1],[-2,0,0,-2,0,2]])"+old[end:];old=old.replace('.mul(K(6))','.mul(K(4))')
old=old.replace('r³=1','r²=1').replace('modulus=r**3-1','modulus=r**2-1').replace('fw=[1,epsilon,1,r*r,epsilon*r*r,r,r,r*r,epsilon*r*r,1,epsilon,epsilon*r]','fw=[r,epsilon*r,1,1,epsilon,1,r,1,epsilon,r,epsilon*r,epsilon]')
old=old.replace('assert s.rem(s.expand(weights[4]-epsilon*r*weights[11]),modulus,r)==0','assert s.rem(s.expand(weights[3]-epsilon*r*weights[11]),modulus,r)==0\n assert s.rem(s.expand(weights[4]-epsilon*weights[11]),modulus,r)==0')
report='''report={'status':'PASS','scope':'ENTIRE GL4 orbit U=<bc,bd,a²,ac-b²,ad,c²+d²+ac>, scalar +/-i,c0. Exactly the t=0 fiber of the geometric maincurve, NOT the wholecurve.',
 'classification':'Exactly one AS4 isomorphism class per Nakayama sign. Full graded Aut=Gm, onlyscalar maps.',
 'full_necessary_QQ':[zero_chart,necessary],'candidate_four_branches':'v11unitnormalize1;p=v3,q=v4,p²=q²=9,v0=-24,v1=-p,v2=4pq/3,v5=v7=-pq/3,v6=9,v8=-5pq/3,v9=0,v10=3.',
 'representative_top_values':{str(j):str(co)for j,co in values.items()},'representative_relation_graph_integer_matrix':integer_graph.tolist(),'relation_graph_scale':4,
 'presentation_convention':'Symmetric polarizations ofq=[bc,bd,a²,ac-b²,ad,c²+d²+ac] plus(i/4)*sum_k M_kj*(wedgeab,ac,ad,bc,bd,cd)_k.',
 'full_normalizer_orbit':'A*diag(1,r,1,epsilon),r²=epsilon²=1. Roots(p,q) changeby(epsilon*r*p,epsilon*q),faithfullytransitiveonallfourpoints;stabilizeronlyr=epsilon=1,soAut=Gm.',
 'dual_H':H,'outer_rank':4,'middle_rank':6,'Koszul_filtration':fil,'filtration_witness':str(witness_path.relative_to(ROOT)),'filtration_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'regularity_argument':'OriginalE=A! exactfinite14641/zero5 andoriginalWperfectpairings identifyEwithfiniteapolarFrobeniusalgebra. Allnineideals/colonsdegree0..4replayedbyindependentnativearithmeticwithallpivotnormsnonzeroconstants. Koszulfiltrationlemma=>E/A Koszul,HS4,AS4. No inferencefromfiniteprimalgrowthalone.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Nonzerotmaincurve/boundaries/otherconfigurations/rankdrops/generalbase/globalclassification/independentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=str)+'\\n');print('PASS DOUBLE_ROOT_CURVE_ZERO_ONE_AS4_CLASS_FULL_AUT_Gm',flush=True)
'''
Path('code/verify_scalar_quarter_two_point_unbalanced_double_curve_zero_complete.py').write_text(old+report)
