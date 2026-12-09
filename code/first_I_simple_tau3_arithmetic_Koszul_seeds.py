#!/usr/bin/env python3
"""Actual F5/F13 Koszul-filtration seeds for the four reduced tau3 records.

Only primes5,13,at most32 simple roots total,120s/record,600s whole,2GiB.
All source scalars must be integral at the declared simple field prime.
"""
import itertools,json,resource,signal,time
from flint import fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from finite_left_Koszul_filtration_search import search


class PrimeField:
    zero=0;one=1
    def __init__(self,p):assert p in[5,13];self.p=p;self.order=p
    def add(self,a,b):return(a+b)%self.p
    def neg(self,a):return-a%self.p
    def sub(self,a,b):return(a-b)%self.p
    def mul(self,a,b):return a*b%self.p
    def inv(self,a):assert a%self.p;return pow(a,-1,self.p)
    def scalar(self,a):a=fmpq(a);return int(a.numerator)%self.p*pow(int(a.denominator)%self.p,-1,self.p)%self.p
    def rref(self,rows):
        A,rank=nmod_mat(rows,self.p).rref();piv=[next(j for j in range(A.ncols())if A[i,j])for i in range(rank)];return[[int(A[i,j])for j in range(A.ncols())]for i in range(A.nrows())],rank,piv
    def matmul(self,A,B):
        C=nmod_mat(A,self.p)*nmod_mat(B,self.p);return[[int(C[i,j])for j in range(C.ncols())]for i in range(C.nrows())]


def run():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_arithmetic_Koszul';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();records0=json.loads((ROOT/'work/first_I_simple_tau3_actual_fields/report.json').read_text())['records'];records=[];attempts=0
    for number,field in enumerate(records0):
        assert time.monotonic()-begin<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));folder=work/('field'+str(number));folder.mkdir(exist_ok=True);found=None;failed=[]
        g=[fmpq(c)for c in field['field_polynomial']];ii=[fmpq(c)for c in field['i_polynomial']];top=[[fmpq(c)for c in row]for row in field['original_top_values']];Wcoeff=[[[fmpq(c)for c in q]for q in row]for row in field['actual_tensor']]
        for p in[5,13]:
            denominators=[c.denominator for c in g+ii]+[c.denominator for q in top for c in q]+[c.denominator for row in Wcoeff for q in row for c in q]
            if any(int(d)%p==0 for d in denominators):failed.append({'prime':p,'status':'NONINTEGRAL_PRIMITIVE_COORDINATES_NOT_A_SEED'});continue
            F=PrimeField(p)
            def ev(coeff,x):
                out=0
                for c in reversed(coeff):out=(out*x+F.scalar(c))%p
                return out
            roots=[x for x in range(p)if ev(g,x)==0 and sum(j*F.scalar(c)*pow(x,j-1,p)for j,c in enumerate(g)if j)%p]
            for root in roots:
                attempts+=1;assert attempts<=32;W=[[ev(q,root)for q in row]for row in Wcoeff];imag=ev(ii,root);assert(imag*imag+1)%p==0
                sub=folder/('p'+str(p)+'_root'+str(root));sub.mkdir(exist_ok=True)
                try:
                    basis,NF,mu,checks=apolar(F,W);filtration=search(F,basis,mu,sub)
                    if filtration['status']=='POSITIVE_FINITE_F9_KOSZUL_FILTRATION_DISCOVERY':
                        found={'field_record':number,'field_degree':len(g)-1,'prime':p,'simple_theta_residue':root,'i_residue':imag,'top_residues':[ev(q,root)for q in top],'tensor':W,'quadratic_apolar_checks':checks,'degree_basis_words':{str(d):[list(w)for w in words]for d,words in basis.items()},'right_generator_multiplication':{str(d):[[list(v)for v in row]for row in rows]for d,rows in mu.items()},'filtration':filtration};break
                    failed.append({'prime':p,'root':root,'status':filtration['status'],'counts':filtration['counts']})
                except AssertionError as error:failed.append({'prime':p,'root':root,'status':'SPECIAL_QUADRATIC_FROBENIUS_OR_SOURCE_CHECK_FAILED','error':repr(error)})
            if found:break
        item={'field':number,'positive_seed':found,'failed_attempts':failed};records.append(item);(folder/'report.json').write_text(json.dumps(item,indent=2)+'\n');print('TAU3_ARITHMETIC_KOSZUL_RECORD',number,'positive',found is not None,'failed',len(failed),'seconds',time.monotonic()-begin,flush=True)
    report={'status':'TAU3_REDUCED_FIELD_ARITHMETIC_KOSZUL_SEED_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['All positive filtrations require independent original-source/full-colon replay and the DVR argument.','No AS conclusion follows from failed finite seed searches.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
