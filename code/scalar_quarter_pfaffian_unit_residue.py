"""Global Pfaffian nilpotence by exact Laurent coefficient row operations.

No generic-fiber inference is used. Original Pfaffians and residues have only
specified unit denominators; auxiliary fraction-field image factorization is
used solely to verify the resulting polynomial identity P(R)=0.
"""
import hashlib,json,time
from functools import lru_cache
from itertools import combinations
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
from exact_laurent_polynomial import LocalField,LocalPoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_fixed_projection_kernel import PAIRS

def certify_pfaffian_nilpotence(data,name='parametric',max_seconds=300,allow_univariate_bezout=False):
    params=tuple(data['parameters']);allowed={params.index(p) for p in data['inverted_parameters']}
    assert data['kernel'].shape==(66,9)
    F=s.QQ.frac_field(*params)
    kernel=[[F.from_sympy(c) for c in row] for row in data['kernel'].tolist()]
    ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j) for j in range(9)]+list(map(str,params))),ordering='lex');gens=ctx.gens();den_clear=[0]*len(params)
    for row in kernel:
     for co in row:
      assert len(co.denom)==1
      mon=next(iter(co.denom));assert all(not e or j in allowed for j,e in enumerate(mon))
      den_clear=[max(a,b) for a,b in zip(den_clear,mon)]
    C=[[ctx.constant(0) for j in range(12)] for k in range(12)]
    for row,(j,k) in enumerate(PAIRS):
     terms={}
     for n,co in enumerate(kernel[row]):
      dm,dc=next(iter(co.denom.items()))
      for pm,nc in co.numer.items():
       mon=tuple(int(l==n) for l in range(9))+tuple(e+a-b for e,a,b in zip(pm,den_clear,dm));coef=nc/dc
       qq=fmpq(int(coef.numerator),int(coef.denominator));terms[mon]=terms.get(mon,fmpq(0))+qq
     value=ctx.from_dict(terms);C[j][k]=value;C[k][j]=-value
    print(name,'NATIVE_C_READY','den',den_clear,flush=True)
    @lru_cache(None)
    def pf(ix):
     if not ix:return ctx.constant(1)
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),ctx.constant(0))
    P=pf(tuple(range(6)));sources=[]
    for i,ix in enumerate(combinations(range(12),8)):
     pp=pf(ix)
     if pp:sources.append(pp)
     if i%100==0:print(name,'NATIVE_PF',i,flush=True)
    targets=[P*g for g in gens[:9]];G=LocalField(params,allowed)
    def group(pp,degree):
     dd={}
     for mon,co in pp.to_dict().items():
      wm,pm=mon[:9],mon[9:];assert sum(wm)==degree
      block=dd.setdefault(wm,{});block[pm]=block.get(pm,fmpq(0))+co
     return {wm:LocalPoly(G,G.context.from_dict(value)) for wm,value in dd.items()}
    source_rows=[group(pp,4) for pp in sources];target_rows=[group(pp,4) for pp in targets];psrow=group(P,3);mons=sorted({m for row in source_rows+target_rows for m in row});mi={m:j for j,m in enumerate(mons)}
    def monunit(poly):return len(poly)==1 and all(not e or j in allowed for j,e in enumerate(poly.monoms()[0]))
    def unit(co):return not co.imag and monunit(co.real)
    rows=[{mi[m]:co for m,co in row.items()} for row in source_rows];units=[{j for j,co in row.items() if unit(co)} for row in rows];targetrows=[{mi[m]:co for m,co in row.items()} for row in target_rows];start=time.monotonic();piv=[];print(name,'START',len(rows),len(mons),'den_clear',den_clear,flush=True)
    bezout_events=[]
    for rank in range(min(len(rows),len(mons))):
     candidate=None
     for i in range(rank,len(rows)):
      if units[i]:
       score=len(rows[i])
       if candidate is None or score<candidate[0]:candidate=(score,i,min(units[i]))
     if candidate is None:
      if not allow_univariate_bezout:break
      from scalar_quarter_univariate_bezout_pivot import append_bezout_unit_row
      event=append_bezout_unit_row(rows,units,rank,G,unit,max_seconds=max_seconds)
      if event is None:break
      bezout_events.append(event);i=len(rows)-1;candidate=(len(rows[i]),i,min(units[i]))
      print(name,'BEZOUT_UNIT',len(bezout_events),'sources',len(event['source_rows']),flush=True)
     _,i,j=candidate;assert j not in piv
     rows[rank],rows[i]=rows[i],rows[rank];units[rank],units[i]=units[i],units[rank]
     co=rows[rank][j];assert unit(co);prow={k:value/co for k,value in rows[rank].items()};rows[rank]=prow
     for other in range(rank+1,len(rows)):
      if j not in rows[other]:continue
      factor=rows[other][j];row=rows[other];uset=units[other]
      for k,value in prow.items():
       new=row.get(k,G.zero)-factor*value
       if new:
        row[k]=new
        if unit(new):uset.add(k)
        else:uset.discard(k)
       else:row.pop(k,None);uset.discard(k)
     piv.append(j)
     if len(piv)%25==0:print(name,'UNIT_RANK',len(piv),'seconds',round(time.monotonic()-start,2),flush=True)
     if time.monotonic()-start>max_seconds:raise TimeoutError('Bounded exact residue verification')
    print(name,'UNIT_REDUCTION',len(piv),'residual_sources',sum(bool(r) for r in rows[len(piv):]),'seconds',round(time.monotonic()-start,2),flush=True)
    for target in targetrows:
     for rank,j in enumerate(piv):
      if j not in target:continue
      factor=target[j]
      for k,value in rows[rank].items():
       new=target.get(k,G.zero)-factor*value
       if new:target[k]=new
       else:target.pop(k,None)
    assert all(monunit(co.den) for row in targetrows for co in row.values())
    # Independent arithmetic comparison with the previously validated Gaussian fraction backend.
    LG=G;GG=GaussianMultivariateFunctionField(*params)
    def complex_image(c):return GaussianMultivariateFraction(GG,c.num,GG.polynomial_zero,c.den,False)
    values=[LG.one,LG(-2)]+[LocalPoly(LG,t+1) for t in LG.context.gens()]
    divisors=[LG.one,LG(-2)]
    for j in allowed:
     exp=tuple(int(k==j) for k in range(len(params)))
     values.extend([LocalPoly(LG,LG.polynomial_one,exp),LocalPoly(LG,LG.context.gen(0)+1,tuple(2*e for e in exp))])
     divisors.extend([LocalPoly(LG,LG.context.gen(j)),LocalPoly(LG,LG.polynomial_one,exp)])
    checks=0
    for aa in values:
     for bb in values:
      assert complex_image(aa+bb)==complex_image(aa)+complex_image(bb)
      assert complex_image(aa-bb)==complex_image(aa)-complex_image(bb)
      assert complex_image(aa*bb)==complex_image(aa)*complex_image(bb);checks+=3
     for bb in divisors:
      assert complex_image(aa/bb)==complex_image(aa)/complex_image(bb);checks+=1
    print(name,'INDEPENDENT_COEFFICIENT_CONTROLS',checks,'PASS',flush=True)
    localized_residues=targetrows
    targetrows=[{j:complex_image(c) for j,c in row.items()} for row in targetrows];psrow={mon:complex_image(c) for mon,c in psrow.items()};G=GG

    # Find and verify the residual-image column space over the fraction field.
    echelon=[];basis=[];pivotrows=[]
    for col in range(len(mons)):
     vec=[row.get(col,G.zero) for row in targetrows];original=list(vec)
     for pivot,e in zip(pivotrows,echelon):
      factor=vec[pivot]
      if factor:vec=[a-factor*b for a,b in zip(vec,e)]
     if any(vec):
      pivot=next(j for j,c in enumerate(vec) if c);factor=vec[pivot];echelon.append([c/factor for c in vec]);pivotrows.append(pivot);basis.append(original)
     if len(basis)==9:break
    r=len(basis);print(name,'RESIDUAL_IMAGE_RANK',r,'seconds',round(time.monotonic()-start,2),flush=True)
    # Every original residual column is checked in the displayed echelon span.
    for col in range(len(mons)):
     vec=[row.get(col,G.zero) for row in targetrows]
     for pivot,e in zip(pivotrows,echelon):
      factor=vec[pivot]
      if factor:vec=[a-factor*b for a,b in zip(vec,e)]
     assert not any(vec)
    result={'name':name,'source_count':len(sources),'w_degree4_monomials':len(mons),'unit_pivot_rank':len(piv),'residual_image_rank':r,'seconds':time.monotonic()-start,'all_original_denominators_known_units':True,'explicit_extra_parameter_units':[str(params[j]) for j in sorted(allowed)]}
    if r<=4:
     zero=(0,)*r
     def mul(A,B):
      out={}
      for ma,ca in A.items():
       for mb,cb in B.items():
        m=tuple(a+b for a,b in zip(ma,mb));out[m]=out.get(m,G.zero)+ca*cb
      return {m:c for m,c in out.items() if c}
     powers={}
     for j in range(9):
      lin={tuple(int(k==i) for k in range(r)):echelon[i][j] for i in range(r) if echelon[i][j]};powers[j,0]={zero:G.one};powers[j,1]=lin;powers[j,2]=mul(lin,lin);powers[j,3]=mul(powers[j,2],lin)
     image={}
     for mon,co in psrow.items():
      pp={zero:co}
      for j,e in enumerate(mon):
       if e:pp=mul(pp,powers[j,e])
      for m,c in pp.items():image[m]=image.get(m,G.zero)+c
     image={m:c for m,c in image.items() if c};result['P_vanishes_identically_on_residual_image']=not image
     print(name,'P_IMAGE_ZERO',not image,'terms',len(image),'seconds',round(time.monotonic()-start,2),flush=True)
     if not image:result['conclusion']='Global P^4 ideal membership follows from unit-only row operations and P(residual)=0;all parameters in the original localization,not merely generic.'

    assert r<=4 and result.get('P_vanishes_identically_on_residual_image'), 'The current residue does not prove nilpotence.'
    if allow_univariate_bezout:result['bezout_unit_events']=bezout_events
    result.pop('seconds',None)
    result['status']='PASS'
    result['nilpotence_power']=4
    result['all_495_Pfaffians_checked']=True
    result['coefficient_independent_controls']=checks
    result['parameters']=list(map(str,params))
    result['inverted_parameters']=[str(params[j]) for j in sorted(allowed)]
    result['C_unit_denominator_cleared']=list(map(int,den_clear))
    result['source_Pfaffian_digest']=hashlib.sha256(('\n'.join(str(pp) for pp in sources)).encode()).hexdigest()
    result['input_kernel_digest']=hashlib.sha256(json.dumps([[str(c) for c in row] for row in data['kernel'].tolist()]).encode()).hexdigest()
    result['unit_pivot_columns']=piv
    result['degree4_monomial_layout_digest']=hashlib.sha256(json.dumps([list(map(int,m)) for m in mons]).encode()).hexdigest()
    result['auxiliary_fraction_field_basis']=[[str(G.to_sympy(c)) for c in column] for column in echelon]
    # Original residues are Laurent-polynomial data: the auxiliary basis is only a field factorization witness.
    result['localized_residue_terms']=[[
     {'w_monomial':list(map(int,mons[j])),
      'parameter_numerator':[[list(map(int,m)),str(co.numerator),str(co.denominator)] for m,co in value.num.to_dict().items()],
      'unit_denominator_exponents':list(map(int,value.den_exp))}
     for j,value in sorted(row.items())] for row in localized_residues]
    return result
