"""Pole-free h1 projective plane on x=y=n,n!=-1.

The old denominator A=n^2-t^2+1 cancels by exact polynomial divisions.
The twelve top coordinates have common denominator 2(n+1).
"""
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import archive


def frame():
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');C=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));G=fmpq_mpoly_ctx.get(('n','t','S','F','W'));n,t,S,F,W=G.gens();zero=G.constant(0);A=n*n-t*t+1;d=2*(n+1)
    def lift(text,homogeneous):
        out=zero
        for(hh,ss,ff,xx,yy,tt),co in fmpq_mpoly(text,C).to_dict().items():
            assert int(ss+ff)<=homogeneous;out+=G.from_dict({(int(xx+yy),int(tt),int(ss),int(ff),homogeneous-int(ss+ff)):co})
        return out
    denominator=lift(D['auxiliary_denominator'],0);assert denominator==-A*(n+1)/30;aux=[]
    for text in D['auxiliary_numerators']:
        raw=lift(text,1);divided=raw//A;assert divided*A==raw;aux.append(-60*divided)
    u,g,j=aux;top=[zero]*12;top[4]=d*S;top[5]=d*F;top[7]=g;top[9]=j;top[11]=d*W;top[1]=2*((n-2)*top[4]-t*top[5]+u);top[3]=(n-2)*top[4]-2*u;top[6]=t*top[5]-u;top[8]=u
    L=[[lift(text,0)for text in row]for row in D['linear_rows']]
    assert not L[0][2]and not L[0][10]and not L[1][10]
    for row,k in zip(L,[0,2,10]):
        numerator=-sum((c*v for a,(c,v)in enumerate(zip(row,top))if a!=k),zero);value=numerator//row[k];assert value*row[k]==numerator;top[k]=value
    assert all(not sum((c*v for c,v in zip(row,top)),zero)for row in L)
    assert top[4]==d*S and top[5]==d*F and top[11]==d*W
    for q in top:
        for m,c in q.to_dict().items():assert sum(m[2:])==1 and c.denominator==1 and max(m[:2])<=6 and abs(int(c.numerator)).bit_length()<=40000
    encode=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    return {'common_denominator':encode(d),'top_coordinate_numerators':list(map(encode,top)),'all_three_L_identities_exact':True,'old_A_pole_cancels_in_all_three_auxiliary_coordinates_and_final_top':True,'projective_plane_identity_submatrix_coordinates':[4,5,11],'generic_family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'}
