import sys,json,time
from pathlib import Path
ns={};exec(Path('work/2626_y_line_actual_extra_family.py').read_text().split('mode=sys.argv')[0],ns);globals().update(ns)
from apolar_linear_multivariate_filtration import certify_apolar_linear_multivariate_filtration
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
start0=time.monotonic();dummy=s.Symbol('t',real=True)
ww=[s.expand(K.to_sympy(co).subs(r,-2))for co in W]
R0=DM.from_Matrix(s.Matrix([[s.expand(K.to_sympy(co).subs(r,-2))for co in row]for row in relations.to_list()])).convert_to(s.QQ_I)
orth=R0.transpose().nullspace().to_Matrix();B=GaussianMultivariateFunctionField(dummy)
dual=[[(i,j,B.from_sympy(orth[k,4*i+j]))for i,j in itertools.product(range(4),repeat=2)if orth[k,4*i+j]]for k in range(orth.rows)]
HD,steps=hilbert(dual,B,5);assert HD==[1,4,6,4,1,0];print('ACTUAL_QI_QUADRATIC_DUAL_146410_PASS',flush=True)
known=[s.Matrix([0,0,1,0]),s.Matrix([0,1,-1,0]),s.Matrix([1,s.I,1,s.I]),s.Matrix([1,-s.I,1,-s.I])]
gf=json.loads(Path('work/2633_y_extra_GF_cycle_filtration_2.json').read_text());oldtable={int(i):e for i,e in gf['filtration']['table'].items()}
spaces={0:s.zeros(0,4)};points=[];table={}
for idx in oldtable:
 node=gf['nodes'][idx];ids=node['origin']['span_points'];raw=s.Matrix.vstack(*[known[j].T for j in ids]);RR,piv=raw.rref();spaces[idx]=RR[:len(piv),:]
for idx,(smaller,row,target)in oldtable.items():
 points.append(spaces[idx][row,:].T);table[idx]=(smaller,len(points)-1,target)
fil=certify_apolar_linear_multivariate_filtration(ww,(dummy,),spaces,points,table,int(gf['filtration']['full']),None,(0,))
print('ACTUAL_QI_ALL_NINE_COLONS_KOSZUL_AS4_PASS',time.monotonic()-start0,flush=True)
report={'status':'ACTUAL_CLOSED_Y_MINUS_ONE_EXTRA_AS4_KOSZUL_PROOF_PASS','scope':'One constructed r=-2,y=-1 AS4 object, no ambient coverage/global family AS claim','P':str(s.factor(K.to_sympy(P).subs(r,-2))),'generic_family_original_verification':True,'sample_v':list(map(str,[s.expand(c.subs(r,-2))for c in v])),'dual_H':HD,'filtration':fil,'spaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'points':[[str(c)for c in p]for p in points],'original_W_sample':list(map(str,ww)),'seconds':time.monotonic()-start0}
Path('work/2634_extra_y_sample_exact_Koszul.json').write_text(json.dumps(report,indent=2)+'\n')
