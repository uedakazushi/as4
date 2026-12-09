"""Exact finite apolar colons over a native quadratic function field.

Modular samples choose pivots only. Full row reconstruction, ideal inclusion,
and each original colon map are checked over the characteristic-zero field.
With no unit callback this is a generic-field certificate only. A callback
must verify every recorded norm to make any uniform-fiber claim.
Optional flattening_pivots supplies exact minor indices; full original-map
reconstruction still certifies their rank. Optional unit_pivot_search tries
other minors only after the callback raises NonUnitPivotError; arithmetic
assertions propagate. The default choice of pivots is unchanged.
"""
from itertools import combinations

class NonUnitPivotError(AssertionError):
    """An explicitly rejected localization pivot; arithmetic errors are not caught."""

class Matrix:
    def __init__(self,rows,ncols,F):
        assert all(len(row)==ncols for row in rows)
        self.data=rows;self.rows=len(rows);self.cols=ncols;self.F=F
    def extract(self,rows,cols):
        rows=list(rows);cols=list(cols)
        return Matrix([[self.data[i][j]for j in cols]for i in rows],len(cols),self.F)
    def transpose(self):return Matrix([[self.data[i][j]for i in range(self.rows)]for j in range(self.cols)],self.rows,self.F)
    def vstack(self,other):
        assert self.cols==other.cols
        return Matrix(self.data+other.data,self.cols,self.F)
    def __mul__(self,other):
        assert self.cols==other.rows
        return Matrix([[sum((self.data[i][k]*other.data[k][j]for k in range(self.cols)),self.F.zero)for j in range(other.cols)]for i in range(self.rows)],other.cols,self.F)
    def equals(self,other):
        return self.rows==other.rows and self.cols==other.cols and all(not(a-b)for row,rr in zip(self.data,other.data)for a,b in zip(row,rr))
    def is_zero(self):return all(not co for row in self.data for co in row)

def certify(w,F,sample,prime,subspaces,points,filtration,full,unit_callback=None,coordinate_data=None,flattening_pivots=None,unit_pivot_search=False,pivot_priority="lex"):
    assert not unit_pivot_search or unit_callback is not None
    assert pivot_priority in ("lex","swap_first_two","reverse")
    norms=[]
    def matrix(rows,ncols):return Matrix([[F(co)for co in row]for row in rows],ncols,F)
    def eye(n):return matrix([[int(i==j)for j in range(n)]for i in range(n)],n)
    def pivot_columns(rows,ncols):
        data=[list(map(sample,row))for row in rows];pivot=0;columns=[]
        order = (reversed(range(ncols)) if pivot_priority == "reverse" else
                 ([1,0]+list(range(2,ncols)) if pivot_priority == "swap_first_two" and ncols>1 else range(ncols)))
        for col in order:
            choice=next((j for j in range(pivot,len(data))if data[j][col]%prime),None)
            if choice is None:continue
            data[pivot],data[choice]=data[choice],data[pivot];iv=pow(data[pivot][col],-1,prime)
            data[pivot]=[x*iv%prime for x in data[pivot]]
            for row in range(len(data)):
                if row==pivot:continue
                co=data[row][col]
                if co:data[row]=[(a-co*b)%prime for a,b in zip(data[row],data[pivot])]
            columns.append(col);pivot+=1
            if pivot==len(data):break
        return columns
    def gauss_inverse(M):
        assert M.rows==M.cols;n=M.rows;left=[list(row)for row in M.data];right=eye(n).data;det=F.one
        for col in range(n):
            choice=next(j for j in range(col,n)if left[j][col])
            if choice!=col:det=-det
            left[col],left[choice]=left[choice],left[col];right[col],right[choice]=right[choice],right[col]
            pivot=left[col][col];assert pivot;det*=pivot
            iv=F.one/pivot;left[col]=[co*iv for co in left[col]];right[col]=[co*iv for co in right[col]]
            for row in range(n):
                if row==col:continue
                co=left[row][col]
                if co:
                    left[row]=[a-co*b for a,b in zip(left[row],left[col])]
                    right[row]=[a-co*b for a,b in zip(right[row],right[col])]
        result=Matrix(right,n,F);assert(M*result).equals(eye(n));nn=det.norm();assert nn
        if unit_callback:unit_callback(nn)
        norms.append(nn)
        return result
    def inverse(M):
        try:return gauss_inverse(M)
        except ZeroDivisionError:
            if not unit_pivot_search:raise
            # A unit matrix over a product algebra can have no unit entry in
            # its first column. Cayley-Hamilton avoids intermediate division.
            from exact_etale_matrix_inverse import division_free_inverse_rows
            rows,det=division_free_inverse_rows(M.data,F,unit_callback)
            norms.append(det.norm())
            return Matrix(rows,M.cols,F)
    def basis(M,selected_rows=None):
        def result(B,cols,rows):
            if selected_rows is not None:selected_rows[:]=rows
            return B,cols
        if not unit_pivot_search:
            if not M.rows:return result(M,[],[])
            rows=pivot_columns(M.transpose().data,M.rows);rank=len(rows)
            if not rows:
                assert M.is_zero()
                return result(matrix([],M.cols),[],[])
            B=M.extract(rows,range(M.cols));cols=pivot_columns(B.data,B.cols);assert len(cols)==rank
            BB=B.extract(range(rank),cols);BI=inverse(BB)
            assert M.equals(M.extract(range(M.rows),cols)*BI*B),'Exactrowreconstruction'
            return result(B,cols,rows)
        if not M.rows:return result(M,[],[])
        rows=pivot_columns(M.transpose().data,M.rows);rank=len(rows)
        if not rows:
            assert M.is_zero()
            return result(matrix([],M.cols),[],[])
        rowsets=[tuple(rows)]
        orders=[list(reversed(range(M.rows)))]+[list(range(k,M.rows))+list(range(k))for k in range(1,min(M.rows,20))]
        for order in orders:
            chosen=pivot_columns(M.extract(order,range(M.cols)).transpose().data,M.rows)
            rr=tuple(order[j]for j in chosen)
            if len(rr)==rank and rr not in rowsets:rowsets.append(rr)
        failures=[]
        for rr in rowsets:
            B=M.extract(rr,range(M.cols));cols=pivot_columns(B.data,B.cols);assert len(cols)==rank
            colsets=[tuple(cols)]
            if M.cols<=8:colsets+=list(combinations(range(M.cols),rank))
            else:
                column_orders=[list(reversed(range(M.cols)))]+[list(range(k,M.cols))+list(range(k))for k in range(1,min(M.cols,24))]
                for order in column_orders:
                    jj=pivot_columns(B.extract(range(rank),order).data,B.cols)
                    if len(jj)==rank:colsets.append(tuple(order[j]for j in jj))
            for cc in dict.fromkeys(colsets):
                BB=B.extract(range(rank),cc)
                # Reject modularly singular candidates before exact inversion.
                if len(pivot_columns(BB.data,rank))!=rank:continue
                try:BI=inverse(BB)
                except NonUnitPivotError as error:failures.append(str(error));continue
                assert M.equals(M.extract(range(M.rows),cc)*BI*B),'Exactrowreconstruction'
                return result(B,list(cc),list(rr))
        raise NonUnitPivotError(('NO_GLOBAL_UNIT_PIVOT',M.rows,M.cols,rank,failures[:8]))
    def ann(M):
        B,cols=basis(M);free=[j for j in range(M.cols)if j not in cols]
        normalized=inverse(B.extract(range(B.rows),cols))*B if cols else B
        data=[[F.zero for _ in free]for _ in range(M.cols)]
        for j,c in enumerate(free):
            data[c][j]=F.one
            for k,p in enumerate(cols):data[p][j]=-normalized.data[k][c]
        result=Matrix(data,len(free),F);assert(M*result).is_zero();return result
    w=list(map(F,w));assert len(w)==256;coords={0:eye(1)};words={0:[0]};dims=[1];representatives={0:[{0:F.one}]}
    for degree in range(1,5):
        width=4**(4-degree);M=matrix([w[j*width:(j+1)*width]for j in range(4**degree)],width)
        if coordinate_data is None:
            if flattening_pivots is not None and degree in flattening_pivots:
                rows,piv=map(list,flattening_pivots[degree]);B=M.extract(rows,range(width))
                assert len(rows)==len(piv) and len(set(rows))==len(rows) and len(set(piv))==len(piv)
            else:
                rows=[];B,piv=basis(M,selected_rows=rows)
            coords[degree]=M.extract(range(M.rows),piv)*inverse(B.extract(range(B.rows),piv));words[degree]=rows;dims.append(B.rows)
            assert (coords[degree]*M.extract(rows,range(width))).equals(M)
            representatives[degree]=[{word:F.one}for word in rows]
        else:
            reps=[{int(word):F(co)for word,co in row.items()}for row in coordinate_data['representatives'][degree]]
            rank=len(reps);C=matrix(coordinate_data['coordinates'][degree],rank);assert C.rows==4**degree
            original_images=matrix([[sum((co*M.data[word][j]for word,co in row.items()),F.zero)for j in range(width)]for row in reps],width)
            assert(C*original_images).equals(M),'Prescribedbasisoriginalmap'
            representative_images=matrix([[sum((co*C.data[word][j]for word,co in row.items()),F.zero)for j in range(rank)]for row in reps],rank)
            assert representative_images.equals(eye(rank)),'Prescribedbasisfreecoordinates'
            coords[degree]=C;representatives[degree]=reps;dims.append(rank);words[degree]=[sorted(row)for row in reps]
        print('NATIVE_APOLAR_FLAT_PASS',degree,dims[-1],flush=True)
    assert dims==[1,4,6,4,1]
    spaces={j:matrix(rows,4)for j,rows in subspaces.items()};points=[tuple(map(F,p))for p in points]
    def multiplication(degree,p):
        data=coords[degree+1].data
        return Matrix([[sum((co*p[k]*data[4*word+k][j]for word,co in rep.items()for k in range(4)),F.zero)for j in range(dims[degree+1])]for rep in representatives[degree]],dims[degree+1],F)
    ideals={0:{degree:matrix([],dims[degree])for degree in range(5)}}
    for j in filtration:
        S=spaces[j];assert basis(S)[0].rows==S.rows;ideal={0:matrix([],1)}
        for degree in range(1,5):
            rows=[]
            for row in S.data:rows.extend(multiplication(degree-1,tuple(row)).data)
            ideal[degree]=basis(matrix(rows,dims[degree]))[0]
        ideals[j]=ideal;print('NATIVE_APOLAR_IDEAL_PASS',j,flush=True)
    for j,(smaller,letter,target)in filtration.items():
        S,U,p=spaces[j],spaces[smaller],points[letter];combined=U.vstack(matrix([list(p)],4));rank=basis(combined)[0].rows
        assert rank==U.rows+1==S.rows and(S*ann(combined)).is_zero()
        for degree in range(4):
            eq=multiplication(degree,p)*ann(ideals[smaller][degree+1]);rank=basis(eq)[0].rows if eq.cols else 0
            assert ideals[target][degree].rows==dims[degree]-rank,(j,degree,'ColonDimension')
            assert(ideals[target][degree]*eq).is_zero(),(j,degree,'ColonContainment')
        assert ideals[target][4].rows==1;print('NATIVE_APOLAR_COLON_PASS',j,flush=True)
    assert ideals[full][1].rows==4
    return {'dimensions':dims,'colon_table':filtration,'ideal_dimensions':{j:[I[d].rows for d in range(5)]for j,I in ideals.items()},'basis_words':words,'pivot_norms':norms,'uniformity':'Onlygenericfieldidentities'if unit_callback is None else'Allrecordedpivotnormswerecheckedbythecallersunitcriterion'}
