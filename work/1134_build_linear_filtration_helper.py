from pathlib import Path
p=Path('code/apolar_filtration.py').read_text();p=p.replace('def certify_apolar_filtration(w, a, filtration=None):\n    filtration = STANDARD_FILTRATION if filtration is None else filtration','def certify_apolar_linear_filtration(w, a, subspaces, points, filtration, full):')
p=p.replace('value.subs(a,2)','value.subs(a,3)').replace('%17','%41').replace(',17)',',41)').replace('modular_pivots(sample(matrix.T))','modular_pivots(sample(matrix.T),41)').replace('modular_pivots(sample(result))','modular_pivots(sample(result),41)').replace('modular_pivots(sample(flat.T))','modular_pivots(sample(flat.T),41)').replace('modular_pivots(sample(row_basis))','modular_pivots(sample(row_basis),41)')
start=p.index('    ideals = {0:');end=p.index('    return {',start)
p=p[:start]+'''    subspaces={j:reduced(S)for j,S in subspaces.items()};points=[reduced(p)for p in points]
    ideals = {0:{n:sp.zeros(0,dimensions[n])for n in range(5)}}
    def multiplication(n,point):
        return reduced(sp.Matrix(len(words[n]),dimensions[n+1],lambda row,col:sum(point[k]*coordinates[n+1][4*words[n][row]+k,col]for k in range(4))))
    for identifier in filtration:
        S=subspaces[identifier];ideal={0:sp.zeros(0,1)}
        assert basis(S)[0].rows==S.rows
        for n in range(1,5):
            products=sp.Matrix.vstack(*[multiplication(n-1,S[row,:])for row in range(S.rows)])
            ideal[n]=basis(products)[0]
        ideals[identifier]=ideal
    for identifier,(smaller,letter,target)in filtration.items():
        S=subspaces[identifier];T=subspaces[smaller];p=points[letter]
        combined=sp.Matrix.vstack(T,p.T);assert basis(combined)[0].rows==T.rows+1==S.rows
        assert reduced(S*annihilator(combined))==sp.zeros(S.rows,combined.cols-basis(combined)[0].rows)
        for n in range(4):
            equations=reduced(multiplication(n,p)*annihilator(ideals[smaller][n+1]))
            rank=basis(equations)[0].rows if equations.cols else 0
            assert ideals[target][n].rows==dimensions[n]-rank,(identifier,n,'dimension')
            assert reduced(ideals[target][n]*equations)==sp.zeros(ideals[target][n].rows,equations.cols),(identifier,n,'containment')
        assert ideals[target][4].rows==1
    assert full in ideals and ideals[full][1].rows==4
'''+p[end:];p=p.replace("'colon_table':{mask:{'smaller':j,'letter':x,'colon':c} for mask,(j,x,c) in filtration.items()}","'colon_table':{mask:{'smaller':j,'point':x,'colon':c}for mask,(j,x,c)in filtration.items()}")
p=p.replace('"""Finite apolar multiplication/colon certificate over Q[a]/(a^4+1).','"""Independent exact certificates for filtrations by arbitrary linear subspaces.\n\nFinite apolar multiplication/colon certificate over Q[a]/(a^4+1).');Path('code/apolar_linear_filtration.py').write_text(p)
