from pathlib import Path
src=Path('work/2411_binary_T7_finite_flags.py').read_text();exec(compile(src[:src.index('results=[]')],'work/2411_seed_setup','exec'))
seeds=[]
for label,eta,rr,mu,z in [('eta_positive',3*tt,K.from_sympy(s.I*s.sqrt(6)/6),-tt/4,K.one/4-K.from_sympy(s.I*s.sqrt(6)/6)),('eta_negative',-3*tt,K.from_sympy(s.I*s.sqrt(3)/5),-3*tt/20,-K.convert(s.Rational(9,20))-K.from_sympy(s.I*s.sqrt(3)/5))]:
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 f=mapF(ns['f']);assert z**3==f
 v=[K.zero]*12;v[1]=(K.one-rr)/4;v[2]=mapF(ns['lambdaF']);v[8]=(K.one+3*rr)/8;v[9]=mu;v[11]=z
 for j in [0,4,7]:v[j]=z*mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))
 for j in [3,5,6,10]:v[j]=mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))/z
 values=[str(s.simplify(s.expand(K.to_sympy(co))))for co in v];seeds.append({'case':label,'t':'sqrt(7)','eta':'3*sqrt(7)'if label=='eta_positive'else'-3*sqrt(7)','r':str(s.simplify(s.expand(K.to_sympy(rr)))),'Z':str(s.simplify(s.expand(K.to_sympy(z)))),'v':values});print('EXACT_T7_SEED',label,values,flush=True)
report={'status':'PASS_EXACT_CONSTRUCTED_SEEDS','normalization':'3v1+2v8=1','scope':'Two complete closed T7 AS4 classes; all original seed Pfaffians and GL equivalence checked by companion full verifier','seeds':seeds};Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_auxiliary_ramification_seeds.json').write_text(json.dumps(report,indent=2)+'\n')
