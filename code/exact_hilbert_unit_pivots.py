"""Exact quotient bases by rational-unit Gaussian pivots over a polynomial family."""
from sympy.polys.matrices import DomainMatrix

def exact_hilbert_units(relations,K,last_degree):
    mult={i:{i:K.one} for i in range(4)};dims=[1,4];reports=[]
    for n in range(2,last_degree+1):
        data={}
        for pre in range(dims[n-2]):
            for ell,rel in enumerate(relations):
                row={}
                for i,j,c in rel:
                    for k,v in mult[4*pre+i].items():
                        key=4*k+j;row[key]=row.get(key,K.zero)+c*v
                row={k:v for k,v in row.items() if v}
                if row:data[len(relations)*pre+ell]=row
        shape=(len(relations)*dims[n-2],4*dims[n-1]);matrix=DomainMatrix(data,shape,K)
        active=[dict(row) for row in data.values()];pivots=[];pivotrows=[];pivotvalues=[];unit_count=0
        while active:
            choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if v.numer.is_ground and v.denom.is_ground]
            assert choices, 'Nonzero residual without a rational-unit pivot'
            _,idx,col=min(choices);unit_count+=1
            row=active.pop(idx);pivot=row[col];pivotvalues.append(str(pivot));row={j:v/pivot for j,v in row.items()};pivots.append(col);pivotrows.append(row)
            new=[]
            for other in active:
                c=other.get(col,K.zero)
                if c:
                    other=dict(other)
                    for j,v in row.items():
                        value=other.get(j,K.zero)-c*v
                        if value:other[j]=value
                        else:other.pop(j,None)
                if other:new.append(other)
            active=new
        free=[j for j in range(shape[1]) if j not in pivots];coord={j:{i:K.one} for i,j in enumerate(free)}
        for col,row in reversed(list(zip(pivots,pivotrows))):
            out={}
            for j,v in row.items():
                if j==col:continue
                for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
            coord[col]={j:v for j,v in out.items() if v}
        quotient=DomainMatrix({j:row for j,row in coord.items() if row},(shape[1],len(free)),K)
        assert (matrix*quotient).is_zero_matrix
        dims.append(len(free));reports.append({'degree':n,'shape':shape,'rank':len(pivots),'dimension':len(free),'unit_pivots':unit_count,'pivot_columns':pivots,'pivot_values':pivotvalues,'free_columns':free});mult=coord
        print('unit pivot degree',n,'dimension',len(free),'pivots',len(pivots),'unit',unit_count,flush=True)
    return dims,reports
