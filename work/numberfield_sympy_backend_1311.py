"""Independent exact certificates for filtrations by arbitrary linear subspaces.

Finite apolar multiplication/colon certificate over an explicit number field.
The default remains Q[a]/(a^4+1).

The caller must supply a twisted cyclic tensor and the mathematical proof
that its apolar quotient is a two-sided Frobenius algebra. This module only
verifies the finite linear algebra used by the Koszul-filtration lemma.
"""
import sympy as sp
from verify_clifford_ore_repeated import modular_pivots


STANDARD_FILTRATION = {1:(0,0,1), 2:(0,1,2), 3:(2,0,9),
                       9:(1,3,3), 11:(3,3,11), 15:(11,2,15)}


def certify_apolar_linear_filtration(w, a, subspaces, points, filtration, full,
                                    modulus=None, sample_prime=41, sample_a=3):
    modulus = a**4+1 if modulus is None else modulus
    assert sp.Poly(modulus,a,domain=sp.QQ).is_irreducible
    assert int(sp.together(modulus.subs(a,sample_a)).as_numer_denom()[0]) % sample_prime == 0

    def reduce(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,modulus,a),modulus,a))

    def reduced(matrix):
        return matrix.applyfunc(reduce)

    def sample(matrix):
        def mod(value):
            n, d = sp.cancel(value.subs(a,sample_a)).as_numer_denom()
            return int(n)*pow(int(d)%sample_prime,-1,sample_prime)%sample_prime
        return matrix.applyfunc(mod)

    def basis(matrix):
        if matrix.rows == 0:
            return matrix, []
        rows = modular_pivots(sample(matrix.T),sample_prime)
        result = matrix[rows,:]
        columns = modular_pivots(sample(result),sample_prime)
        assert len(rows) == len(columns)
        if not rows:
            assert reduced(matrix) == sp.zeros(*matrix.shape)
            return result, columns
        determinant = reduce(result[:,columns].det())
        assert sp.invert(determinant,modulus,a) is not None
        assert reduced(matrix-matrix[:,columns]*result[:,columns].inv()*result) == sp.zeros(*matrix.shape)
        return result, columns

    def annihilator(matrix):
        row_basis, columns = basis(matrix)
        free = [i for i in range(matrix.cols) if i not in columns]
        result = sp.zeros(matrix.cols,len(free))
        normalized = reduced(row_basis[:,columns].inv()*row_basis) if columns else row_basis
        for j,c in enumerate(free):
            result[c,j] = 1
            for k,pivot in enumerate(columns):
                result[pivot,j] = -normalized[k,c]
        return result

    w = reduced(w)
    coordinates, words, dimensions, rank_report = {0:sp.ones(1,1)}, {0:[0]}, [1], []
    for n in range(1,5):
        flat = sp.Matrix(4**n,4**(4-n),list(w))
        rows = modular_pivots(sample(flat.T),sample_prime)
        row_basis = flat[rows,:]
        columns = modular_pivots(sample(row_basis),sample_prime)
        determinant = reduce(row_basis[:,columns].det())
        assert sp.invert(determinant,modulus,a) is not None
        coordinates[n] = reduced(flat[:,columns]*row_basis[:,columns].inv())
        assert reduced(coordinates[n]*row_basis-flat) == sp.zeros(*flat.shape)
        words[n] = rows
        dimensions.append(len(rows))
        rank_report.append({'degree':n,'rows':rows,'columns':columns,'unit_minor':str(determinant)})
    assert dimensions == [1,4,6,4,1]
    subspaces={j:reduced(S)for j,S in subspaces.items()};points=[reduced(p)for p in points]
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
    return {'dimensions':dimensions,'basis_words':words,'unit_minors':rank_report,
            'coordinates':{n:str(matrix) for n,matrix in coordinates.items()},
            'ideal_dimensions':{mask:[ideal[n].rows for n in range(5)] for mask,ideal in ideals.items()},
            'colon_table':{mask:{'smaller':j,'point':x,'colon':c}for mask,(j,x,c)in filtration.items()}}
