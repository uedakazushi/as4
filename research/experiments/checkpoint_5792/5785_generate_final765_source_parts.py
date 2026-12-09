from pathlib import Path
p=Path('code/first_I_double_cubic_fixed_curve_exclusion.py');s=p.read_text();r=Path('work/5775_tau2_six_candidate_RUR.py').read_text();body=r[r.index('def key(ex):'):r.index(";Path('work/5775_tau2_six_candidate_RUR.json')")];a=body.index('def membership(');b=body.index('cubs=',a)
helper='''def membership(proof,sources,targets,degree):
 mons=monomials(5,degree);cols=proof['source_columns'];dd=[sources[k].to_dict()for k in cols];td=[p.to_dict()for p in targets];A=fmpq_mat([[p.get(e,fmpq(0))for p in dd]for e in mons]);B=fmpq_mat([[p.get(e,fmpq(0))for p in td]for e in mons]);Y=fmpq_mat([[fmpq(c)for c in row]for row in proof['Y']]);assert A*Y==B and proof['all_monomial_rows']==len(mons);return proof
'''
body=body[:a]+helper+body[b:];body=body.replace("quadproof=membership([q*c", "quadproof=membership(literal['quadric_membership'],[q*c").replace("cubicproof=membership([q*c", "cubicproof=membership(literal['cubic_membership'],[q*c").replace(";plane=json.load(open('work/5730_double_r2_simple_plane.json'))['matrix']",'')
head='''\ndef verify_tau2_six_point_exhaustion(tau2model,literal,plane):
 st=time.monotonic();cx,Q,Phi,P,top=tau2model;W=cx.gens();z=cx.constant(0);d={'restricted12top':list(map(str,top))};G=[fmpq_mpoly(text,cx)for text in literal['quadric_GB_basis']]
'''
s+=head+'\n'.join(' '+line for line in body.splitlines())+'\n assert out["univariate_polynomial"]==literal["univariate_polynomial"] and out["coordinate_polynomials"]==literal["coordinate_polynomials"] and out["top12_polynomials"]==literal["top12_polynomials"]\n assert out["simple_plane_degree"]==4 and out["outside_simple_plane_degree"]==2\n return out\n'
g=Path('work/5779_tau2_extra_two_growth.py').read_text();gb=g[g.index('mod=fmpq_poly([1,0,0,0,1])'):g.index(";Path('work/5779_tau2_extra_two_growth.json')")];s+='\ndef verify_tau2_extra_growth(model,rur):\n st=time.monotonic();m=model;lit=rur\n'+'\n'.join(' '+line for line in gb.splitlines())+'\n assert out["status"]=="PASS_BOTH_EXTRA_TAU2_CANDIDATES_NON_AS_A4_37"\n return out\n';p.write_text(s)
