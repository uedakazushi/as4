"""Complete e=0 boundary candidates and reduction of all remaining candidates."""
from pathlib import Path
import json
from verify_cy_one_commutator_double_split_full_decomposable_regular_extension import (K,P,M,Z,V,S,T,H,KK,x,g,construct,polynomial_value,linear_for)
from verify_cy_one_commutator_double_split_full_decomposable_ed_atlas import substitute
from verify_cy_one_commutator_double_split_external_both import D,B


def boundary_values(sign,X,Y):
 z=sign*KK/S;v=-KK*KK/S;y=-H*KK/S if sign==-1 else Y
 values={x[2]:X,x[6]:z,x[7]:y,x[8]:v}
 values[x[4]]=-(S*T*y*y+H*H*KK*KK)/(KK*KK*P)
 L=M/(KK*P)
 values[x[5]]=L*(y-H*z)+v/KK
 values[x[1]]=L*(values[x[5]]-H*X-S)+z/KK
 values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+y/KK
 values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/KK
 values.update({x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:KK,x[14]:T,g:K(1)/8})
 return values

def main():
 root=Path(__file__).resolve().parents[1];b=B[4,:];Q=D-b.T*D[1,:]-D[:,1]*b+D[1,1]*b.T*b
 minus=boundary_values(-1,Z,V)
 assert minus[x[4]]==-H*H/S
 assert all(not polynomial_value(q,minus) for q in Q)
 e_minus=K.zero;d_minus=-2*P*KK*KK/S
 assert KK*P*minus[x[6]]-M*minus[x[8]]-2*KK*KK==d_minus
 plus=boundary_values(1,Z,V);delta=V+H*KK/S
 short=(S*P*Z-P-2*M)*delta+KK/8
 loc=linear_for([P,S,T,H,KK]);qvalues={}
 for i in range(6):
  for j in range(i,6):
   q=polynomial_value(Q[i,j],plus)
   if q:
    qvalues[i,j]=q;ratio=q/short
    assert loc.isunit(K.from_sympy(K.to_sympy(ratio).as_numer_denom()[1]))
 # The delta=0 line contains no candidates, with no m=0 exception.
 q44=substitute(qvalues[4,4],3,-H*KK/S)
 assert q44==-T*M*M*H*H/(S*P**4)
 q02=substitute(substitute(qvalues[0,2],3,-H*KK/S),1,K.zero)
 assert q02==-K.one/(4*P)
 # On delta!=0, block swap lands in the complete e*d chart199.
 ep=KK*KK*P/(S*T);dp=-KK*P*delta/H;cp=2*KK-32*M*delta
 target_x4=-H*H/S-H*KK*cp/(16*S*dp)
 assert -H*H*Z-target_x4==-H*H*short/(S*P*delta)
 # The d=0,e!=0 stratum necessarily has f=0, hence S sends it into e=0.
 values,mat,e,f,d,a,c,gs=construct()
 n=M*H*Z*V+2*KK*KK*H*Z+KK*M*P*V-P*V*V+KK**3*P
 assert n==d*(H*KK/T+M*H*f/(P*KK))-S*T*e*f/(16*P*KK)
 # P maps a dense open of the minus boundary into A'=0 of the main chart.
 eP=H*H*(1/S-Z);dP=H*M*(H/S)-P*(-H*H*Z)-2*H*H
 assert dP==-P*eP and S*(H/S)-H==0
 report={'status':'PASS','scope':'All e=0 candidates and all e*d=0 candidates modulo the actual block swap, in the p!=0 decomposable both-external four-cross stratum.',
 'minus_branch':{'x2':'X arbitrary','x6':'-k/s','x7':'-h*k/s','x8':'-k^2/s','x4':'-h^2/s','others':'FD3','all_Schur_entries_zero':True,'d':'-2*p*k^2/s'},
 'plus_branch':{'x2':'X','x6':'k/s','x7':'Y','x8':'-k^2/s','x4':'-(s*t*Y^2+h^2*k^2)/(k^2*p)','others':'FD3','equation':'(s*p*X-p-2*m)*(Y+h*k/s)+k/8=0','coordinate':'delta=Y+h*k/s!=0','X':'(p+2*m)/(s*p)-k/(8*s*p*delta)'},
 'plus_equivalence':{'all_Schur_divisible_by_equation_with_only_base_denominators':True,'at_delta_zero_Q44':'-t*m^2*h^2/(s*p^4)','at_delta_and_m_zero_Q02':'-1/(4*p)','after_block_swap':'eprime=k^2*p/(s*t), dprime=-k*p*delta/h, fprime=0','residual_x4':'-h^2*boundary_equation/(s*p*delta)'},
 'remaining_boundary_reduction':{'identity':'N=d*(h*k/t+m*h*f/(p*k))-s*t*e*f/(16*p*k)','consequence':'d=0,e!=0 and FD11 imply f=0; S has eprime=-f, so it sends every such candidate into the e=0 branches.'},
 'complete_candidate_coverage':'Every decomposable p!=0 candidate is carried by 1 or S into either the complete e*d chart199 or the minus boundary above. The plus boundary is already an S-image of main-chart points.',
 'minus_to_axis_comparison':{'transformation':'P from196','pprime':'m','mprime':'p','zprime':'h/s','vprime':'-h^2*X','eprime':'h^2*(1/s-X)','dprime':'-p*eprime','Aprime':0,'dense_open_conditions':'m*(X-1/s)!=0'},
 'limitations':['Regularity of the minus branch and the main A/C zero divisors is not decided here.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_boundary_atlas_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete boundary atlas; every candidate reduces to main chart or one affine-line boundary',flush=True)
if __name__=='__main__':main()
