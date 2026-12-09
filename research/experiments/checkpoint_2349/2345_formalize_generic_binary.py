from pathlib import Path
import json
old=json.load(open('work/2339_binary_coordinate_interpolation.json'))['proposal_coefficients_functions_T'];new=json.load(open('work/2340_binary_natural_coordinates.json'))['proposal'];data={'scope':'Exactrationalfunctiontable,acceptedONLYafteroriginalQQ(t)identitiesandnormcheck; genericASconstructedfamily,notambientclassification','kernel_record':json.load(open('work/2325_binary_t_kernel.json')),'old_coefficients':{k:old[k]for k in ['v0','v4','v7']},'natural_coefficients':new,'basis':['1','mu','r','mu*r'],'odd_labels':['v0','v7','v5Z','v10Z'],'parity_rule':'Oddlabels:coeff0,2times t;evenlabels:coeff1,3times t. T=t².'};Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').write_text(json.dumps(data,indent=2)+'\n')
src=Path('work/2342_binary_tower_pfaffian_check.py').read_text();src=src[:src.index("report={'status'")];src=src.replace('import sys,json,itertools,time','import sys,json,itertools,time,hashlib');src=src.replace("start=time.monotonic();t=", "ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_binary_generic_family';input_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';data=json.loads(input_path.read_text())\nstart=time.monotonic();t=");src=src.replace("old=json.load(open('work/2339_binary_coordinate_interpolation.json'))['proposal_coefficients_functions_T'];new=json.load(open('work/2340_binary_natural_coordinates.json'))['proposal']","old=data['old_coefficients'];new=data['natural_coefficients']");src=src.replace("rec=json.load(open('work/2325_binary_t_kernel.json'))","rec=data['kernel_record']");src=src.replace('CubicField','CubicAlgebra');src=src.replace('class Cubic:','class Cubic:')
extra=Path('work/2343_binary_family_specialization_descent.py').read_text();extra=extra[extra.index('from scalar_quarter_parametric_unit_kernel'):extra.index("report={'status'")];a=extra.index("q0=runpy.run_path");b=extra.index('def mapB',a)
seed="""KK=s.QQ.algebraic_field(s.I,s.sqrt(5),s.sqrt(7));k0=s.I*s.sqrt(5);f0=s.sqrt(7)*(3+4*k0)/178;g0=3*(-17+7*k0)/178;v0=s.Matrix([-6*f0,(29+9*k0)/89,-12*f0,(91-27*k0)/89,(-20+3*k0)/89,-2*f0,-g0,f0,g0,-2*f0,-6*f0,1]);v0K=DM.from_Matrix(v0).convert_to(KK).to_list();d0=3*v0K[1][0]+2*v0K[8][0];z0=KK.one/d0;eta0=KK.from_sympy(-2*s.sqrt(7));r0=KK.from_sympy(s.I*s.sqrt(5)/3)
""";extra=extra[:a]+seed+extra[b:];src+='\n'+extra
orbit=Path('work/2344_binary_generic_orbit.py').read_text();orbit=orbit[orbit.index('mr=json.load'):orbit.index("report={'status'")];a=orbit.index('mr=json.load');b=orbit.index('Zinv=',a)
Mcode="""Hmatrix=s.zeros(12)
for col,row,sign in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:Hmatrix[row,col]=sign
assert s.kronecker_product(s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]),s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]))*frame==frame*Hmatrix
indices={pair:j for j,pair in enumerate(PAIRS)};rowmap=[next((j,Hmatrix[i,j])for j in range(12)if Hmatrix[i,j])for i in range(12)];rows=[]
for i,j in PAIRS:
 ii,sg1=rowmap[i];jj,sg2=rowmap[j];sg=sg1*sg2
 if ii>jj:ii,jj=jj,ii;sg=-sg
 rows.append(sg*target[indices[(ii,jj)],:])
JN=s.Matrix.vstack(*rows);free=rec['free'];assert all(not co.free_symbols for co in target[free,:]);MM=(target[free,:].inv()*JN[free,:]).applyfunc(s.expand);assert(target*MM-JN).applyfunc(s.expand)==s.zeros(66,12);assert(MM*MM-s.eye(12)).applyfunc(s.expand)==s.zeros(12);M=MM.tolist();"""
orbit=Mcode+orbit[b:];src+='\n'+orbit
src+='''
# Norm identities give an explicit finite etale rank-six open containing t=0.
Q=t*t;A=Q*Q-25*Q+36;Lpoly=Q*Q-8*Q+25;Kpoly=625*Q*Q-3074*Q+7921
expectedP=3**8*(Q-4)**10*(Q-1)**8*Lpoly*Kpoly**3/(s.Integer(2)**36*A**12);expectedf=(Q-4)**6*Kpoly**3/(s.Integer(2)**24*A**6);expectedS=(Q-4)**2*Lpoly/A**2
assert normP==B(expectedP)and f.norm().norm()==B(expectedf)and S.norm()==B(expectedS)
assert s.discriminant((s.Symbol('eta'))**2-(Q-4)*(4*Q-7),s.Symbol('eta'))!=0
fixed_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_zero_complete_certificate.json';fixed=json.loads(fixed_path.read_text());assert fixed['status']=='PASS'and fixed['filtration']['verified_nonzero_base_field_norm_count']==197 and fixed['original_dual_H']==[1,4,6,4,1,0]
report={'status':'PASS','scope':'CONSTRUCTED GENERIC AS4 FAMILY ONLY. At leasttwoAS4isomorphismclassespergenericfixedbinaryprojection;ambientcandidatecompletenessandspecialfiberregularityOPEN.',
'original_cyclic_constraint_rank':54,'original_kernel_dimension':12,'original_border_pfaffians':verified,'input':str(input_path.relative_to(ROOT)),'input_sha256':hashlib.sha256(input_path.read_bytes()).hexdigest(),
'base':'QQ(i)(t);T=t²,A=T²-25T+36,Delta=(T-4)(4T-7)','tower':'eta²=Delta,mu=(-t*(T²-23T+40)+6eta)/(4A),r²=(T-4)*(T²-8T+10+4t*(T-8)mu)/(2A),Z³=f; finiteetalealgebra,irreducibilityofcubicNOTassumed.',
'coordinate_scale':'u=Z*v;D(u)=3u1+2u8=Z;originalC=N(t)u;noZdivisioninPfaffiancheck','normP':str(s.factor(B.to_sympy(normP))),'normf':str(s.factor(B.to_sympy(f.norm().norm()))),'normS':str(s.factor(B.to_sympy(S.norm()))),
'finite_etale_base_open':'Invert A*(T-4)*(4T-7)*(T-1)*(T²-8T+25)*(625T²-3074T+7921); contains t=0. Explicitrank6familyonthisopen,ASassertionGENERICPOINTONLY.',
'original_specialization_all12_seed_coordinates':True,'all12_zero_fiber_AS_dependency':str(fixed_path.relative_to(ROOT)),'fixed_AS_dependency_sha256':hashlib.sha256(fixed_path.read_bytes()).hexdigest(),
'generic_Koszul_proof':'Finiteetale12coveroverconnectedbaseopencontaining0,soeverygenericcomponentmeetst0. All12t0pointsareoriginalrank6candidatesofthecompletelyprovedASQbb+ccfiber. FiniteMacaulayminorsandoriginalWgivethefiniteflatFrobeniusE14641/zero5onneighborhoodsofthezerofiber. Eachfiniteinternal-degreebarcomplexhasoffdiagonalhomology0atspecialASpoint;semicontinuitygivesgenericToroffdiagonal0forALLdegrees. HencegenericE/A Koszul,andfiniteFrobeniusdualitygivesAS4HS4. DoesNOTassertasingleopenofKoszulnessfrominfinitelymanyopens.',
'cubic_descent':'All256coefficientsofWtilde=Z*G(1/Z)^tensor4*WscaledlieinQQ(i)(t,eta,r);originalscalarcyclicidentitiesfreshlyrechecked.',
'constructed_family_full_isomorphisms':'Withinconstructedgenericfamily,allr/ZchoicesareonefreeS3orbitforeachmu;twoindependentmuvaluesaretwodistinctfullgradedisomorphismclassesatfixedgenerict. Acrossbinaryprojections,only(t,eta)->(-t,-eta),sofullgenericinvariants(T,Y=t*eta),Y²=T*(T-4)*(4T-7). AllgradedAutGm. NongradedisomorphismexistenceviaBell-Zhang;notallungradedautomorphismsgraded.',
'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['NoexhaustivenessofallgenericAScandidatesontheseprojections.','NoASclaimforallclosedparametersoftheexplicitrank6open;finiteexceptions/Koszuluniformityremainopen.','Generalx/yQ,otherglobalstrataandindependentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS CONSTRUCTED_GENERIC_BINARY_AS4_FAMILY_ELLIPTIC_ISOMORPHISMS_FULL_GRADED_AUT',flush=True)
'''
Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py').write_text('"""An explicit generic AS4 binary family, with full isomorphisms inside this family."""\n'+src)
