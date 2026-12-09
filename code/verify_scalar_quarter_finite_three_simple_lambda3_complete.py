"""Integrate the full last finite-three projection: surface and onezero curve."""
import json,hashlib
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];records=[]
for name in('lowopen_complete','onezero_boundary','twozero_exclusion','allzero_excluded','lowopen_isomorphism'):
 path=ROOT/'certificates'/('scalar_quarter_finite_three_simple_lambda3_'+name+'_certificate.json');record=json.loads(path.read_text());assert record['status']=='PASS',name;records.append({'case':name,'certificate':str(path.relative_to(ROOT)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
loc={str(v):v for v in s.symbols('v:15')};low=[loc['v'+str(j)]for j in(0,1,6)];actions=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json').read_text())['all_twelve_exact_actions']
for action in actions:
 images=[s.sympify(action['coordinates'][j],locals=loc)for j in(0,1,6)]
 assert all(any(q==p or q==-p for p in low)for q in images)
 assert s.expand(s.prod(images))in(s.prod(low),-s.prod(low))
report={'status':'PASS','scope':'Complete fixed-iI,c0 simple3_lambda3 projection: two disjoint regular strata, whole lowopen surface and whole onezero curve; all candidate exclusions/coverage, all values, all iso/Aut.','projection':'U=<ab-d²,ac-d²,bc-d²,ad,bd,cd>','lowopen_surface':{'equation':'T²=r²-s²+1','domain':'r*s*(s+1)*(r-s)*(r-s-1)*(T-1)*(r-T-s+1)!=0','all_values':'Koszul ASregular4,NakiI','isomorphisms':'identity or (r,s,T)->(1/r,-s/r,T/r)','Aut':'Gm x C2 iff r=-1,T=0,s²=2; Gm otherwise'},'onezero_curve':{'domain':'u*(4u²+1)!=0','all_values':'Koszul ASregular4,NakiI','isomorphisms':'uprime=+-u','Aut':'Gm'},'families_disjoint':'Full U stabilizer preserves zero/nonzero low product; all twelve signed low actions checked.','allzero_and_twozero_excluded':True,'dependencies':records,'limitations':['Independent mathematical audit andnoveltysearchpending.','Thiscompletesoneprojectionandwithpreviousresultsthe31finite-threeprojections;globalAS4classificationstillincomplete.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_complete_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:complete final finite-three lambda3 projection, surface+curve/allisoAut',flush=True)
