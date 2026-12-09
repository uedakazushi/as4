from pathlib import Path
s=Path('work/4742_universal_quadric_linear_syzygies.py').read_text().replace('from flint import fmpq,','sys.path.insert(0,\'work\')\nfrom 4743_placeholder import reduce_constraints\nfrom flint import fmpq,').replace('from 4743_placeholder import reduce_constraints',"import runpy\nreduce_constraints=runpy.run_path('work/4743_exact_binomial_constraint_reduction.py')['reduce_constraints']").replace('for degree in range(3):','for degree in range(2,5):')
a=s.index(' rows=[{j:c for j,c in r.items() if c}');b=s.index('summary={',a)
s=s[:a]+" rows=[{j:c for j,c in r.items() if c} for r in rowmap.values()];original_rows=len(rows);variables,lift,rows,reduction_stats=reduce_constraints(rows,unknown);"+s[b:]
s=s.replace("'forced_zero_variables':len(forced)","'forced_zero_variables':reduction_stats['forced_zero_original_variables'],'binomial_unions':reduction_stats['binomial_unions'],'binomial_passes':reduction_stats['passes']").replace("'deduplicated_equations':len(rows)","'deduplicated_equations':len(rows)")
a=s.index('  for f in free:\n');b=s.index('  EV=nmod_mat',a)
s=s[:a]+'''  for f in free:
   v=[0]*180;coefs={variables[f]:1}
   for i,k in enumerate(piv):
    co=-int(E[i,f])%prime
    if co:coefs[variables[k]]=co
   for root,co in coefs.items():
    for j,w in lift[root]:v[j//width]=(v[j//width]+co*qmod(w)*values[j%width])%prime
   evaluated.append(v)
'''+s[b:]
a=s.index('transpose=nmod_mat(',s.index('assert rho==15;'));b=s.index('solutions=[];evaluated_QQ=[]',a);body=s[a:b].strip().rstrip(';');s=s[:a]+'\n if rank:\n  '+body+'\n else:\n  selected_rows=[];det=1;X=fmpq_mat(0,15)\n '+s[b:]
a=s.index('  data=[{} for _ in range(180)];');b=s.index('  polynomials=[pc.from_dict',a)
s=s[:a]+'''  data=[{} for _ in range(180)];coefs={variables[f]:fmpq(1)}
  for i,k in enumerate(piv):
   if X[i,c]:coefs[variables[k]]=X[i,c]
  for root,co in coefs.items():
   for j,w in lift[root]:
    value=co*w
    if value:data[j//width][pm[j%width]]=value
'''+s[b:]
s=s.replace('4742_','4743_').replace('NO_COMPLETE_POLYNOMIAL_SYZYGY_BASIS_THROUGH_DEGREE_TWO_NOT_NONEXISTENCE','NO_COMPLETE_POLYNOMIAL_SYZYGY_BASIS_THROUGH_DEGREE_FOUR_NOT_NONEXISTENCE')
Path('work/4743_universal_quadric_linear_syzygies.py').write_text(s)
