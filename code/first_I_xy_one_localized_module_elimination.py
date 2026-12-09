"""Bounded localized module elimination by units and polynomial Bezout.

No dense matrix inverse is formed.Active source rows<=40,columns<=300,
UFcomplexity16384,coefficient40000bits,120s per pivot/mixing stage.
Whole callers retain600s/2GiB.All elementary operations are recorded.
"""
import math,time
from flint import fmpz,fmpz_poly,fmpq_poly
from first_I_univariate_fraction import UF,UZERO,UONE


def encode(c):return [[str(x)for x in c.num.coeffs()],[str(x)for x in c.den.coeffs()]]
def decode(c):return UF(fmpz_poly([fmpz(x)for x in c[0]]),fmpz_poly([fmpz(x)for x in c[1]]))
def primitive(p):
    g=math.gcd(*(abs(int(x))for x in p.coeffs()));q=p//fmpz_poly([g]);return -q if q.leading_coefficient()<0 else q
def polynomial_fraction(p):
    den=math.lcm(*(int(c.denominator)for c in p.coeffs()))if p else 1;return UF(fmpz_poly([int(c*den)for c in p.coeffs()]),fmpz_poly([den]))


class Elimination:
    def __init__(self,S,label):self.S=primitive(S);self.label=label;self.operations=[];self.start=time.monotonic();self.max_complexity=0;self.gcd_operations=0
    def bound(self,c):
        self.max_complexity=max(self.max_complexity,c.complexity());assert c.complexity()<=16384,'UFcomplexity16384';assert all(abs(int(x)).bit_length()<=40000 for p in[c.num,c.den]for x in p.coeffs()),'coefficient40000bit';return c
    def unit(self,p):
        assert p
        while p.degree()>0:
            g=p.gcd(self.S)
            if g.degree()==0:return False
            p=p//g
        return True
    def add_unit(self,p):
        assert p;p=primitive(p//p.gcd(p.derivative()))if p.degree()>0 else fmpz_poly([1]);self.S=primitive((self.S//self.S.gcd(p))*p);assert self.S.degree()<=24000;self.operations.append({'op':'localize','polynomial':[str(c)for c in p.coeffs()]})
    def combination(self,a,b):
        assert self.unit(a.den)and self.unit(b.den);g=a.num.gcd(b.num);h,x,y=fmpq_poly(a.num.coeffs()).xgcd(fmpq_poly(b.num.coeffs()));scale=g.leading_coefficient();assert h*fmpq_poly([scale])==fmpq_poly(g.coeffs());x,y=polynomial_fraction(x*scale),polynomial_fraction(y*scale);p,q=a.num//g,b.num//g;assert p*g==a.num and q*g==b.num;aa=x*UF(a.den);bb=y*UF(b.den);cc=-UF(q)*UF(a.den);dd=UF(p)*UF(b.den);assert aa*dd-bb*cc==UF(a.den*b.den);return [aa,bb,cc,dd],g
    def run(self,matrix,target):
        assert matrix and len(matrix[0])<=300;rows=[r[:]for r in matrix[:40]];pending=[r[:]for r in matrix[40:]];rank=0;stage=time.monotonic();mixes=0
        while rank<target:
            assert time.monotonic()-stage<120,'module pivot stage120seconds';assert len(rows)<=40
            if not rows:assert pending;rows.append(pending.pop(0))
            candidates=sorted((c.complexity(),i,j)for i,row in enumerate(rows)for j,c in enumerate(row)if c);assert candidates,'generic module rank smaller than target';hit=next(((i,j)for complexity,i,j in candidates if self.unit(rows[i][j].num)),None)
            if hit is None:
                choice=None;attempts=0
                # Row/column Bezout operations use no parameter inversion.
                for direction in['row','column']:
                    outer=range(len(rows[0]))if direction=='row'else range(len(rows))
                    for k in outer:
                        values=[(rows[i][k].complexity(),i,rows[i][k])for i in range(len(rows))if rows[i][k]]if direction=='row'else[(rows[k][j].complexity(),j,rows[k][j])for j in range(len(rows[0]))if rows[k][j]];values.sort(key=lambda v:v[0])
                        if len(values)<2:continue
                        first=values[0]
                        for second in values[1:5]:
                            attempts+=1;g=first[2].num.gcd(second[2].num)
                            if self.unit(g):choice=direction,k,first[1],second[1];break
                            if attempts>=128:break
                        if choice or attempts>=128:break
                    if choice or attempts>=128:break
                if choice:
                    direction,k,i,j=choice;a,b=(rows[i][k],rows[j][k])if direction=='row'else(rows[k][i],rows[k][j]);coeff,g=self.combination(a,b);aa,bb,cc,dd=coeff;self.gcd_operations+=1;assert self.gcd_operations<=1024
                    if direction=='row':
                        left,right=rows[i],rows[j];rows[i]=[self.bound(aa*x+bb*y)for x,y in zip(left,right)];rows[j]=[self.bound(cc*x+dd*y)for x,y in zip(left,right)]
                    else:
                        for collection in[rows,pending]:
                            for row in collection:x,y=row[i],row[j];row[i]=self.bound(aa*x+bb*y);row[j]=self.bound(cc*x+dd*y)
                    self.operations.append({'op':direction+'_Bezout','fixed_index':k,'first':i,'second':j,'coefficients':list(map(encode,coeff)),'gcd':[str(c)for c in g.coeffs()]});mixes+=1;assert mixes<=128;continue
                # An explicit extra unit gives a valid additional open.
                complexity,i,j=candidates[0];self.add_unit(rows[i][j].num);hit=i,j
            i,j=hit;pivot=rows[i][j];assert self.unit(pivot.num)and self.unit(pivot.den);normalized=[self.bound(c/pivot)for c in rows[i]];out=[]
            for k,row in enumerate(rows):
                if k==i:continue
                c=row[j];out.append([self.bound(a-c*b)if c else a for col,(a,b)in enumerate(zip(row,normalized))if col!=j])
            newpending=[]
            for row in pending:
                c=row[j];newpending.append([self.bound(a-c*b)if c else a for col,(a,b)in enumerate(zip(row,normalized))if col!=j])
            rows,pending=out,newpending
            while pending and len(rows)<40:rows.append(pending.pop(0))
            self.operations.append({'op':'unit_pivot','row':i,'column':j,'pivot':encode(pivot),'active_rows_after':len(rows),'pending_rows_after':len(pending)});rank+=1;mixes=0;stage=time.monotonic();print('LOCAL_MODULE_PIVOT',self.label,rank,'active',len(rows),'columns',len(rows[0])if rows else 0,'Sdegree',self.S.degree(),'seconds',time.monotonic()-self.start,flush=True)
        return {'status':'EXACT_LOCALIZED_MODULE_RANK_LOWER','label':self.label,'target_rank':target,'input_shape':[len(matrix),len(matrix[0])],'max_active_rows':40,'max_UF_complexity':self.max_complexity,'Bezout_operations':self.gcd_operations,'operations':self.operations,'localization_polynomial':[str(c)for c in self.S.coeffs()],'localization_degree':self.S.degree()}
