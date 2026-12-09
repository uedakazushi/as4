from pathlib import Path
p=Path('code/apolar_multivariate_filtration.py').read_text();p=p.replace('def certify_apolar_multivariate_filtration(w,parameters,filtration,localization,sample_values):','def certify_apolar_linear_multivariate_filtration(w,parameters,subspaces,points,filtration,full,localization,sample_values):')
start=p.index(' ideals={0:');end=p.index(' return {',start)
p=p[:start]+''' subspaces={j:reduced(S)for j,S in subspaces.items()};points=[reduced(p)for p in points]
 ideals={0:{n:s.zeros(0,dims[n])for n in range(5)}}
 def multiplication(n,point):
  return reduced(s.Matrix(len(words[n]),dims[n+1],lambda row,col:sum(point[k]*coords[n+1][4*words[n][row]+k,col]for k in range(4))))
 for identifier in filtration:
  S=subspaces[identifier];ideal={0:s.zeros(0,1)};assert basis(S)[0].rows==S.rows
  for n in range(1,5):
   products=s.Matrix.vstack(*[multiplication(n-1,S[row,:])for row in range(S.rows)]);ideal[n]=basis(products)[0]
  ideals[identifier]=ideal
 for identifier,(smaller,letter,target)in filtration.items():
  S=subspaces[identifier];T=subspaces[smaller];p=points[letter];combined=s.Matrix.vstack(T,p.T);rank=basis(combined)[0].rows;assert rank==T.rows+1==S.rows
  assert reduced(S*ann(combined))==s.zeros(S.rows,combined.cols-rank)
  for n in range(4):
   eq=reduced(multiplication(n,p)*ann(ideals[smaller][n+1]));rank=basis(eq)[0].rows if eq.cols else 0
   assert ideals[target][n].rows==dims[n]-rank,(identifier,n,'dimension')
   assert reduced(ideals[target][n]*eq)==s.zeros(ideals[target][n].rows,eq.cols),(identifier,n,'containment')
  assert ideals[target][4].rows==1
 assert full in ideals and ideals[full][1].rows==4
'''+p[end:];Path('code/apolar_linear_multivariate_filtration.py').write_text(p)
