"""All-fiber rank lower bounds by exact minor gcds over a localized QQ(i) curve."""
from itertools import combinations
import sympy as s

def verify_rank_by_minor_gcd(matrix,rank,K,field,localization,name,sample=None,prime=None):
    rows=len(matrix);cols=len(matrix[0]);assert all(len(row)==cols for row in matrix)
    assert rows>=rank and cols>=rank and rank>0
    def polynomial_unit(pp):
        if not pp:return False
        while pp.degree()>0:
            common=pp.gcd(localization)
            if common.degree()==0:return False
            pp=pp.exquo(common)
        return True
    for row in matrix:
        for co in row:assert polynomial_unit(K.to_fraction_field(field,co).denom),('Nonregularinput',name)
    def pivots(data,ncols):
        data=[list(map(sample,row))for row in data];p=0;out=[]
        for col in range(ncols):
            choice=next((j for j in range(p,len(data))if data[j][col]%prime),None)
            if choice is None:continue
            data[p],data[choice]=data[choice],data[p];iv=pow(data[p][col],-1,prime);data[p]=[x*iv%prime for x in data[p]]
            for j in range(len(data)):
                if j!=p:
                    co=data[j][col];data[j]=[(a-co*b)%prime for a,b in zip(data[j],data[p])]
            out.append(col);p+=1
            if p==len(data):break
        return out
    candidates=[]
    if sample is not None:
        assert prime
        order=list(range(rows));reversed_order=list(reversed(order))
        for order in(order,reversed_order):
            transposed=[[matrix[j][k]for j in order]for k in range(cols)];chosen=pivots(transposed,len(order))
            if len(chosen)==rank:candidates.append(tuple(sorted(order[j]for j in chosen)))
    candidates+=list(combinations(range(rows),rank));seen=set();common=field.field.ring.zero;records=[]
    for rowset in candidates:
        if rowset in seen:continue
        seen.add(rowset);volume={():K.one}
        for idx in rowset:
            nxt={}
            for selected,co in volume.items():
                for j,value in enumerate(matrix[idx]):
                    if j in selected or not value:continue
                    new=tuple(sorted(selected+(j,)));term=co*value
                    if sum(k>j for k in selected)%2:term=-term
                    nxt[new]=nxt.get(new,K.zero)+term
            volume={cc:co for cc,co in nxt.items()if co}
        for columnset,value in volume.items():
            if not value:continue
            co=K.to_fraction_field(field,value);assert polynomial_unit(co.denom),('Nonregularminor',name)
            pp=co.numer
            while pp.degree()>0:
                factor=pp.gcd(localization)
                if factor.degree()==0:break
                pp=pp.exquo(factor)
            common=pp if not common else common.gcd(pp)
            records.append({'rows':rowset,'columns':columnset,'primitive_numerator_after_known_units_removed':s.sstr(pp.as_expr())})
            if common.degree()==0:
                print('UNIVARIATE_REGULAR_RANK_GCD_PASS',name,rank,len(records),flush=True)
                return {'case':name,'rank_lower_bound':rank,'minor_gcd_is_unit':True,'selected_minors':records}
    raise AssertionError(('Nonunitmaximalminorgcd',name,s.sstr(common.as_expr())))
