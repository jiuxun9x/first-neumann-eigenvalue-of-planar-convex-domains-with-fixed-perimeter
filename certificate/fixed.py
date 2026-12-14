"""Outward fixed point intervals for the model estimates (52 decimal places)."""
from fractions import Fraction as Q
from math import isqrt
D=10**52
class I:
 __slots__=('l','h')
 def __init__(z,l,h=None):
  if h is None:
   if type(l) is I:z.l,z.h=l.l,l.h
   elif type(l) is int:z.l=z.h=l*D
   else:t=Q(str(l))*D;z.l=int(t//1);z.h=-int((-t)//1)
  else:z.l=l;z.h=h
 def __neg__(x):return I(-x.h,-x.l)
 def __add__(x,y):
  if type(y) is not I:y=I(y)
  return I(x.l+y.l,x.h+y.h)
 __radd__=__add__
 def __sub__(x,y):return x+-y
 def __rsub__(x,y):return y+-x
 def __mul__(x,y):
  if type(y) is int:return I(x.l*y,x.h*y) if y>=0 else I(x.h*y,x.l*y)
  if type(y) is not I:y=I(y)
  if x.l>=0 and y.l>=0:return I(x.l*y.l//D,-((-x.h*y.h)//D))
  v=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
  return I(min(v)//D,-((-max(v))//D))
 __rmul__=__mul__
 def __truediv__(x,y):
  if type(y) is int:
   assert y>0
   return I(x.l//y,-((-x.h)//y))
  if type(y) is not I:y=I(y)
  assert y.l>0
  return x*I(D**2//y.h,-((-D**2)//y.l))
 def __rtruediv__(x,y):return I(y)/x
 def __pow__(x,k):
  assert k>=0
  if k==0:return I(1)
  if k==1:return x
  a=x**(k//2);a=a*a
  return a*x if k%2 else a
 def sqrt(x):
  assert x.l>=0
  return I(isqrt(x.l*D),isqrt(x.h*D)+1)
 def mid(x):
  t=(x.l+x.h)//2
  return I(t,t)
 def __repr__(x):return str((x.l/D,x.h/D))
def B(a,b):return I(I(a).l,I(b).h)
pi=B('3.14159265358979323846264338327950288419716939937510','3.14159265358979323846264338327950288419716939937511')

# Independent rational check of the only transcendental input.
def atan_inv(q,n):
 return sum((-1)**i*Q(1,(2*i+1)*q**(2*i+1)) for i in range(n+1))
assert Q(pi.l,D)<16*atan_inv(5,39)-4*atan_inv(239,12)
assert 16*atan_inv(5,40)-4*atan_inv(239,13)<Q(pi.h,D)
