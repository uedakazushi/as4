"""Bounded rational interpolation with exact positive division verification.

Degree12 numerator/denominator,16 splitprimes,25 interpolation+4 check
values from at most256 T values/prime.All returned field coordinates retain
degree100/40000bit gates.No stopped symbolic inverse or gate is changed.
Only the final exact original multiplication identity accepts a result.
"""
import math
import sympy as sp
from flint import fmpq,nmod_poly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_hi_quartic_coefficient_algebra import Element
from first_I_hi_native_quotient import field_bounds


def reconstruct_integer_fraction(a,m):
    a%=m
    if not a:return fmpq(0)
    bound=math.isqrt(m//2);r0,r1=m,a;t0,t1=0,1
    while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
    if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1 or(r1-a*t1)%m:return None
    return fmpq(r1,t1)


def divide(Q,denominator,targets):
    F=Q.base;B=F.base;D=12;sample_count=25;check_count=4;scalar_cache={}
    coords=lambda c:list(c.a.values)+list(c.b.values)
    da=coords(denominator);rhs=[coords(c)for c in targets];width=len(rhs);assert width<=4
    assert all(not c for c in Q.square.values[1:]);square=Q.square.values[0]
    table=[]
    for i in range(8):
        row=[]
        for j in range(8):
            parity=i//4+j//4;row.append([(k+4*(parity%2),c*(square if parity==2 else B.one))for k,c in F.table[i%4][j%4]])
        table.append(row)
    def key(c):return(str(c.real),str(c.imag),str(c.den))
    def arrays(c):
        kk=key(c)
        if kk not in scalar_cache:
            vals=[]
            for poly in[c.real,c.imag,c.den]:
                d=poly.to_dict();vals.append([fmpq(d.get((j,),0))for j in range(max((int(m[0])for m in d),default=-1)+1)])
            scalar_cache[kk]=vals
        return kk
    dak=list(map(arrays,da));rhsk=[list(map(arrays,row))for row in rhs];tabk=[[[ (k,arrays(c))for k,c in records]for records in row]for row in table]
    def evaluator(p,imag):
        converted={}
        for k,polys in scalar_cache.items():
            converted[k]=[[int(c.numerator)*pow(int(c.denominator),-1,p)%p for c in poly]for poly in polys]
        def value(k,t):
            vals=[]
            for poly in converted[k]:
                z=0
                for c in reversed(poly):z=(z*t+c)%p
                vals.append(z)
            a,b,d=vals
            if not d:return None
            return(a+imag*b)*pow(d,-1,p)%p
        return value
    def interpolate(points,values,p):
        x=nmod_poly([0,1],p);M=nmod_poly([1],p)
        for t in points:M*=x-t
        P=nmod_poly([],p)
        for t,y in zip(points,values):
            L=M//(x-t);P+=L*(y*pow(int(L(t)),-1,p)%p)
        a,b=M,P;s0,s1=nmod_poly([],p),nmod_poly([1],p)
        while b and b.degree()>D:q,r=divmod(a,b);a,b=b,r;s0,s1=s1,s0-q*s1
        if not b:
            if any(values):return None
            return nmod_poly([],p),nmod_poly([1],p)
        if s1.degree()>D or not s1:return None
        iv=pow(int(s1[s1.degree()]),-1,p);return b*iv,s1*iv
    primes=[];p=1000000000
    while len(primes)<16:
        p=int(sp.nextprime(p))
        if p%4==1:primes.append(p)
    residues=None;modulus=1;pattern=None;records=[]
    for index,p in enumerate(primes):
        imag=int(sp.sqrt_mod(-1,p,all_roots=True)[0]);evs=[evaluator(p,imag),evaluator(p,-imag%p)];points=[];values=[[],[]]
        for t in range(1,257):
            if t in[2,4]:continue
            answers=[];bad=False
            for ev in evs:
                av=[ev(k,t)for k in dak];bv=[[ev(k,t)for k in rr]for rr in rhsk]
                if any(v is None for v in av)or any(v is None for row in bv for v in row):bad=True;break
                M=[[0]*8 for _ in range(8)]
                for i,a in enumerate(av):
                    for j in range(8):
                        for k,c in tabk[i][j]:
                            v=ev(c,t)
                            if v is None:bad=True;break
                            M[k][j]=(M[k][j]+a*v)%p
                        if bad:break
                    if bad:break
                if bad:break
                MM=nmod_mat(M,p)
                if not MM.det():bad=True;break
                answer=MM.solve(nmod_mat([[bv[k][i]for k in range(width)]for i in range(8)],p));answers.append([int(answer[i,k])for k in range(width)for i in range(8)])
            if bad:continue
            points.append(t)
            for side in range(2):values[side].append(answers[side])
            if len(points)==sample_count+check_count:break
        if len(points)<sample_count+check_count:records.append({'p':p,'status':'no29unit_samples'});continue
        functions=[];bad=False
        for side in range(2):
            fs=[]
            for k in range(8*width):
                f=interpolate(points[:sample_count],[row[k]for row in values[side][:sample_count]],p)
                if f is None:bad=True;break
                num,den=f
                for t,row in zip(points[sample_count:],values[side][sample_count:]):
                    if not den(t)or int(num(t))*pow(int(den(t)),-1,p)%p!=row[k]:bad=True;break
                if bad:break
                fs.append(f)
            if bad:break
            functions.append(fs)
        if bad:records.append({'p':p,'status':'degree12_or_checkpoint_failure'});continue
        pat=[tuple(f.degree()for f in pair)for pair in functions[0]]
        if pat!=[tuple(f.degree()for f in pair)for pair in functions[1]]:records.append({'p':p,'status':'conjugate_degree_drop'});continue
        if pattern is None:pattern=pat
        if pat!=pattern:records.append({'p':p,'status':'unlucky_degree_drop'});continue
        vector=[]
        for k,pair in enumerate(functions[0]):
            for part,poly in enumerate(pair):
                for j in range(max(poly.degree()+1,0)):
                    a,b=int(poly[j]),int(functions[1][k][part][j]);vector.extend([(a+b)*pow(2,-1,p)%p,(a-b)*pow(2*imag,-1,p)%p])
        if residues is None:residues=vector;modulus=p
        else:
            assert len(residues)==len(vector);iv=pow(modulus,-1,p);residues=[a+modulus*((b-a)*iv%p)for a,b in zip(residues,vector)];modulus*=p
        records.append({'p':p,'status':'CRT_added','sample_T':points})
        if index<2:continue
        rational=[reconstruct_integer_fraction(a,modulus)for a in residues]
        if any(v is None for v in rational):continue
        it=iter(rational);candidates=[]
        for dg in pattern:
            polys=[]
            for degree in dg:
                real={};imaginary={}
                for j in range(max(degree+1,0)):
                    a,b=next(it),next(it)
                    if a:real[(j,)]=a
                    if b:imaginary[(j,)]=b
                polys.append(GaussianMultivariateFraction(B,B.context.from_dict(real),B.context.from_dict(imaginary),B.polynomial_one))
            c=polys[0]/polys[1];field_bounds(c);candidates.append(c)
        outputs=[]
        for k in range(width):
            c=candidates[8*k:8*k+8];outputs.append(NativeQuadraticFraction(Q,Element(F,c[:4]),Element(F,c[4:])))
        if all(value*denominator==target for value,target in zip(outputs,targets)):
            print('BOUNDED_MODULAR_DIVISION_EXACT_POSITIVE',len(outputs),'primes',len(records),'modulus_bits',modulus.bit_length(),flush=True)
            return outputs,{'degree_bound':12,'prime_budget':16,'records':records,'modulus_bits':modulus.bit_length(),'all_exact_original_product_identities_verified':True}
    raise AssertionError(('No exact division reconstruction within16primes/degree12',records))
