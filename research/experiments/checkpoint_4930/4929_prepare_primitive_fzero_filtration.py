from pathlib import Path
s=Path('code/first_I_resonant_fzero_uniform_Koszul.py').read_text().replace('def verify_uniform_fzero(root):','def verify_primitive_fzero(root):')
anchor="tensors=original_tensors(model,F);original=tensors[0]";assert anchor in s
replace="""tensors=original_tensors(model,F)
 scale=(64+44*r)*h**6+4*h**3+20*r-28
 for tensor in tensors:
  tensor['tensor']=[scale*v for v in tensor['tensor']]
  tensor['relation_frame']=[[scale*v for v in row]for row in tensor['relation_frame']]
 model['V']=[scale*v for v in model['V']];model['P']=scale**3*model['P'];model['auxiliary_denominator']=F.one
 delta=3-2*r;cc=model['P']/(h**6*(h**3-delta)**2*(h**3-delta**2));assert cc
 for leaf in [cc.a,cc.b]:assert all(not any(ex)for pol in [leaf.real,leaf.imag,leaf.den]for ex in pol.monoms())
 print('PRIMITIVE_P_FACTOR_CONSTANT',cc,flush=True)
 original=tensors[0]"""
s=s.replace(anchor,replace).replace("assert D.degree()==133 and len(factors)==15 and D.gcd(D.derivative()).degree()==0","assert D.gcd(D.derivative()).degree()==0").replace('PASS_RESONANT_FZERO_UNIFORM_CLOSED_AS_ON_EXPLICIT_DEGREE133_OPEN','PASS_PRIMITIVE_PROJECTIVE_FZERO_FINITE_KOSZUL_GENERIC_LOCALIZATION');s+='\nif __name__=="__main__":\n import sys\n report=verify_primitive_fzero(Path.cwd());Path("work/4929_primitive_fzero_filtration_verified.json").write_text(json.dumps(report,indent=2)+"\\n");print(report["status"],report["factor_count"],report["squarefree_D_degree"],report["seconds"],flush=True)\n';Path('work/4929_primitive_fzero_filtration.py').write_text(s)
