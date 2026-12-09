"""Trusted local scratch cache: common denominator once, binary integer terms."""
import pickle
from flint import fmpz,fmpq

def pack_polynomial(poly):
 if not poly:return(1,0,1,b'',[])
 coefficients=poly.coeffs();den=fmpz(1)
 for c in coefficients:
  d=c.denominator
  if d!=den:den=den.lcm(d)
 degrees=poly.degrees();dimension=len(degrees);maximum=max(map(int,degrees));width=1 if maximum<256 else 2 if maximum<65536 else 4
 exponents=bytearray();numerators=[]
 for i,c in enumerate(coefficients):
  mon=poly.monomial(i)
  if width==1:exponents.extend(int(e)for e in mon)
  else:
   for e in mon:exponents.extend(int(e).to_bytes(width,'little'))
  d=c.denominator;value=c.numerator if d==den else c.numerator*(den//d);numerators.append(int(value))
 return(int(den),dimension,width,bytes(exponents),numerators)

def unpack_polynomial(record,context):
 den,dimension,width,exponents,numerators=record
 if not numerators:return context.constant(0)
 assert den>0 and dimension==len(context.gens())and len(exponents)==len(numerators)*dimension*width
 terms={};step=dimension*width
 for i,value in enumerate(numerators):
  block=exponents[i*step:(i+1)*step]
  mon=tuple(block)if width==1 else tuple(int.from_bytes(block[j:j+width],'little')for j in range(0,step,width))
  terms[mon]=value
 poly=context.from_dict(terms)
 return poly if den==1 else poly/fmpq(den)

def dump_element(stream,element,verify=True,context=None):
 record=pack_polynomial(element.p)
 if context is None:context=element.space.context
 if verify:assert unpack_polynomial(record,context)==element.p
 pickle.dump((record,element.x,element.e),stream,protocol=5)

def read_element(stream,space):
 record,x,e=pickle.load(stream);return space.element(unpack_polynomial(record,space.context),x,e)
