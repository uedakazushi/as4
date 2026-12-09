"""Full original top plane for the quadratic diagonal branch, with h-unit poles only."""
from flint import fmpq_mpoly_ctx,fmpq
from first_I_reflected_regular_points import archive


def frame(r):
    C=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,t,S,F,U=C.gens();zero=C.constant(0);N=h*h+h+1;d=60*h**8;decode=lambda p:C.from_dict({tuple(m):fmpq(c)for m,c in p});aux=[]
    for row in r['auxiliary_coordinates']:
        a,b=decode(row['num']),decode(row['den']);v=(d*a)//b;assert v*b==d*a;aux.append(v)
    assert aux[0]==d*U;WN=decode(r['W_numerator']);k=r['W_h_den_power'];assert k==1;Wtop=(d*WN)//h;assert Wtop*h==d*WN
    top=[zero]*12;top[4]=d*S;top[5]=d*F;top[7]=aux[1];top[9]=aux[2];top[11]=Wtop;top[1]=2*((N-2*h*h)*top[4]-h*t*top[5]+h*aux[0]);v=(N-2*h*h)*top[4];top[3]=v//h-2*aux[0];assert(v//h)*h==v;top[6]=t*top[5]-aux[0];top[8]=h*aux[0]
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');P=fmpq_mpoly_ctx.get(('x','y','t'))
    def lift(text):
        out=zero
        for(a,b,c),value in __import__('flint').fmpq_mpoly(text,P).to_dict().items():
            a,b,c=int(a),int(b),int(c);assert a+b<=8;out+=value*h**(8-a-b)*N**(a+b)*t**c
        return out
    L=[[lift(text)for text in row]for row in D['linear_rows']];assert not L[0][2]and not L[0][10]and not L[1][10]
    for row,j in zip(L,[0,2,10]):
        raw=-sum((a*v for k,(a,v)in enumerate(zip(row,top))if k!=j),zero);value=raw//row[j];assert value*row[j]==raw;top[j]=value
    assert all(not sum((a*v for a,v in zip(row,top)),zero)for row in L);assert t*top[5]-top[6]==d*U
    for q in top:
        data=q.to_dict();assert len(data)<=100000
        for m,c in data.items():assert sum(m[2:])==1 and max(m)<=100 and c.denominator==1 and abs(int(c.numerator)).bit_length()<=40000
    encode=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    return {'common_denominator':encode(d),'top_coordinate_numerators':list(map(encode,top)),'all_three_L_identities_exact':True,'projective_plane_identity_coordinates':['v4','v5','t*v5-v6'],'all_auxiliary_and_final_old_A_and_h_plus_y_poles_removed':True}
