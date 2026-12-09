"""Direct full-relation and bar-complex certificate for a quadratic Frobenius counterexample."""
from itertools import product
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def relation_matrix(relations):
    out=sp.zeros(16,len(relations))
    for col,rel in enumerate(relations):
        for word,coefficient in rel.items():out[4*word[0]+word[1],col]=coefficient
    return out


def full_relations(rel,n):
    words=list(product(range(4),repeat=n));index={word:i for i,word in enumerate(words)};data={};row=0
    for slot in range(n-1):
        for pre in product(range(4),repeat=slot):
            for post in product(range(4),repeat=n-2-slot):
                for col in range(rel.cols):
                    data[row]={index[pre+(i,j)+post]:sp.QQ.from_sympy(rel[4*i+j,col])
                               for i,j in product(range(4),repeat=2) if rel[4*i+j,col]}
                    row+=1
    return DomainMatrix(data,(row,len(words)),sp.QQ),words


def compositions(total,length):
    if length==0:
        if total==0:yield ()
        return
    for first in range(1,min(4,total)+1):
        for tail in compositions(total-first,length-1):yield (first,)+tail


def main():
    root=Path(__file__).resolve().parents[1]
    # A uses six integer relations; E uses ten separately specified integer relations.
    A=relation_matrix([{(0,1):1,(1,0):-1},{(0,2):1,(2,0):-1},
        {(0,3):1,(3,0):-1,(1,2):1,(2,1):-1},
        {(1,3):2,(3,1):2,(2,2):-1},{(0,3):1,(3,0):1,(2,2):2},
        {(1,1):2,(0,2):1,(2,0):1}])
    E=relation_matrix([{(0,0):1},{(0,1):1,(1,0):1},{(0,2):1,(2,0):1,(1,1):-1},
        {(1,2):1,(2,1):1},{(2,2):2,(0,3):-2,(3,0):-2,(1,3):1},
        {(2,3):1},{(3,0):1,(0,3):-1,(1,2):2},{(3,1):1,(1,3):-1},{(3,2):1},{(3,3):1}])
    assert A.rank()==6 and E.rank()==10 and A.T*E==sp.zeros(6,10)
    bases={0:[()],1:list(product(range(4),repeat=1))};coordinates={0:{():{0:sp.QQ.one}},1:{(i,):{i:sp.QQ.one} for i in range(4)}}
    reports=[];edims=[1,4]
    for degree in range(2,6):
        matrix,words=full_relations(E,degree);echelon,pivots=matrix.rref(method='GJ');rows=echelon.to_dod()
        free=[i for i in range(4**degree) if i not in pivots];free_index={j:i for i,j in enumerate(free)}
        coords={words[j]:{i:sp.QQ.one} for i,j in enumerate(free)}
        for i,pivot in enumerate(pivots):coords[words[pivot]]={free_index[j]:-value for j,value in rows[i].items() if j in free_index and value}
        coordinate_matrix=DomainMatrix({i:coords[word] for i,word in enumerate(words) if coords[word]},(4**degree,len(free)),sp.QQ)
        assert (matrix*coordinate_matrix).is_zero_matrix
        bases[degree]=[words[j] for j in free];coordinates[degree]=coords;edims.append(len(free))
        reports.append({'degree':degree,'full_matrix_shape':list(matrix.shape),'rank':len(pivots),'dimension':len(free),
                        'free_words':[list(w) for w in bases[degree]],'pivot_columns':list(pivots)})
    assert edims==[1,4,6,4,1,0]
    assert bases[4]==[(3,1,1,0)]
    # Trace is the coefficient of T Y^2 X; all complementary pairings are explicit.
    pairing_reports=[]
    for degree in range(1,4):
        matrix=sp.Matrix([[sp.QQ.to_sympy(coordinates[4][u+v].get(0,sp.QQ.zero)) for v in bases[4-degree]] for u in bases[degree]])
        assert matrix.det()==-1
        reverse=sp.Matrix([[sp.QQ.to_sympy(coordinates[4][v+u].get(0,sp.QQ.zero)) for u in bases[degree]] for v in bases[4-degree]])
        assert matrix==(-1)**degree*reverse.T
        pairing_reports.append({'degrees':[degree,4-degree],'matrix':[[str(v) for v in matrix.row(i)] for i in range(matrix.rows)],'determinant':'-1'})
    # Independently use the full degree-five relation matrix, not the incremental quotient helper.
    matrix,_=full_relations(A,5);_,pivots=matrix.rref(method='GJ');assert matrix.shape==(1536,1024) and len(pivots)==966
    print('PASS: full quadratic-dual matrices, all sixteen basis words, three Frobenius pairings and full A5 rank966',flush=True)
    # A second non-Koszul witness: normalized bar homology in internal degree five.
    chain_bases={}
    for length in range(1,6):
        chain_bases[length]=[tuple(zip(degrees,indices)) for degrees in compositions(5,length)
                             for indices in product(*[range(edims[d]) for d in degrees])]
    chain_bases[0]=[];differentials={};ranks={}
    for length in range(2,6):
        target_index={word:i for i,word in enumerate(chain_bases[length-1])};data={}
        for col,word in enumerate(chain_bases[length]):
            for slot in range(length-1):
                left,right=word[slot:slot+2];degree=left[0]+right[0]
                if degree>4:continue
                concatenation=bases[left[0]][left[1]]+bases[right[0]][right[1]]
                for idx,value in coordinates[degree][concatenation].items():
                    target=word[:slot]+((degree,idx),)+word[slot+2:];row=target_index[target]
                    old=data.setdefault(row,{}).get(col,sp.QQ.zero);new=old+(-1)**slot*value
                    if new:data[row][col]=new
                    else:data[row].pop(col,None)
        differential=DomainMatrix({i:row for i,row in data.items() if row},(len(chain_bases[length-1]),len(chain_bases[length])),sp.QQ)
        differentials[length]=differential
        if length>=3:assert (differentials[length-1]*differential).is_zero_matrix
        echelon,piv=differential.rref(method='GJ');ranks[length]=len(piv)
        if length==4:
            d4_echelon,d4_pivots=echelon,piv
        print('Bar differential',length,'shape',differential.shape,'rank',len(piv),flush=True)
    dimensions={n:len(chain_bases[n]) for n in range(1,6)}
    homology={n:dimensions[n]-ranks.get(n,0)-ranks.get(n+1,0) for n in range(1,6)}
    assert ranks=={2:0,3:56,4:568,5:966} and homology=={1:0,2:0,3:0,4:2,5:58}
    # Exhibit two actual bar cycles spanning the nonlinear homology.
    free4=[i for i in range(dimensions[4]) if i not in d4_pivots]
    image_coordinates=differentials[5].extract(free4,list(range(dimensions[5]))).transpose()
    _,image_pivots=image_coordinates.rref(method='GJ')
    representatives=[i for i in range(len(free4)) if i not in image_pivots]
    assert len(representatives)==2
    d4rows=d4_echelon.to_dod();cycles=[]
    for idx in representatives:
        free=free4[idx];cycle={free:sp.QQ.one}
        for row,pivot in enumerate(d4_pivots):
            value=d4rows[row].get(free,sp.QQ.zero)
            if value:cycle[pivot]=-value
        column=DomainMatrix({i:{0:c} for i,c in cycle.items()},(dimensions[4],1),sp.QQ)
        assert (differentials[4]*column).is_zero_matrix
        terms=[]
        for i,value in sorted(cycle.items()):
            terms.append({'coefficient':str(value),'bar_factors':[list(bases[degree][j]) for degree,j in chain_bases[4][i]]})
        cycles.append(terms)
    print('Explicit nonlinear bar cycle term counts',[len(cycle) for cycle in cycles],flush=True)
    report={'status':'PASS','scope':'Explicit quadratic graded-symmetric Frobenius algebra of Hilbert series (1+t)^4 that is not Koszul.',
            'primary_question':{'reference':'Bhatoy–Ingalls–LaRoche–Nookala, arXiv:2511.08390v1, Question2.12, p11',
                                'URL':'https://arxiv.org/abs/2511.08390v1','answer':'Yes, by the explicit algebra E verified here.','priority':'Search performed, independent audit and priority unconfirmed.'},
            'A_relations_columns':[[str(v) for v in A[:,j]] for j in range(A.cols)],
            'E_relations_columns':[[str(v) for v in E[:,j]] for j in range(E.cols)],
            'E_full_relation_reports':reports,'E_Hilbert_dimensions':edims,
            'trace':'Coefficient of T Y^2 X; graded symmetric of degree4',
            'Frobenius_pairings':pairing_reports,'A_degree5':{'full_matrix_shape':[1536,1024],'rank':966,'dimension':58},
            'bar_internal_degree5':{'chain_dimensions':dimensions,'differential_ranks':ranks,'Tor_dimensions':homology,
                                    'witness':'dim Tor^E_4(k,k)_5 = 2','explicit_cycle_representatives':cycles},
            'limitations':['Characteristic zero.','Independent mathematical audit pending.','Limited literature search establishes the match to the stated question, not priority.','Question2.13 and global AS4 classification are not resolved.']}
    (root/'certificates/frobenius_nonkoszul_q212_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: explicit affirmative example for Question2.12; dim Tor_4,5=2; no global classification or priority claim',flush=True)


if __name__=='__main__':main()
