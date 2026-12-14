"""Support crossings, reverse pairs and angular budgets."""
if not __debug__: raise RuntimeError("Python assertions required")
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
D=10**18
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
pi=B('3.14159265358979323','3.14159265358979324');p=I(108).sqrt()/(2*pi)
L=[I(1)]
for i in range(1,60):L.append(L[-1]*i/(2*i+1))
@lru_cache(None)
def T(l,h):
 v=I(0,2);z=I(D-h,D-l)
 for i in range(59,-1,-1):v=v*z+L[i]
 return v+I(0,2) # enclose the tail after degree 59
L0=4*pi*pi/27
# F is the cosine cost divided by sqrt(1-r^2), with j added to the cost.
def test(M,r,k,c,j):
 def poly(M,r):
  res=-k*M;vx=-k;vy=I(0)
  y=M*M; z=r*r; S=I(1); V=I(0)
  for i,a0 in enumerate(f):
   n=i+1
   if i:
    V=2*i*(2*r*S+z*V)/(2*i+1)
    S=(1+2*i*z*S)/(2*i+1)
   t=a0 if i else a0+dc*y
   U=y**n/(2*n)
   res=res+t*U*r*S
   vx=vx+t*M*y**i*r*S
   vy=vy+t*U*(S+r*V)
  if dc.h:vx=vx+dc*y*M*r
  return res,vx,vy
 w=k*p+c
 a0,vx,vy=poly(M,r)
 A=T(r.l,r.h)
 F=a0+w*A
 R=1-r*r
 if j.h<0:F=F+j/R.sqrt()
 if j.l>0:F=F+j/(1-I(r.l,r.l)**2).sqrt()
 if F.l>0:return True
 n=M.mid();x=r.mid()
 E=poly(n,x)[0]+w*T(x.l,x.h)
 vy=vy+w*((r*A-1)/R if r.h<99*D//100 else B(-1,-.333))
 if j.h:
  if j.h<0 or r.h<99*D//100:
   vy=vy+j*r/(R*R.sqrt())
   E=E+j/(1-x*x).sqrt()
  else:E=E+j/(1-I(r.l,r.l)**2).sqrt()
 return (E+vx*(M-n)+vy*(r-x)).l>0
def solve(label,lo,hi,ml,mh,k,c,j):
 lo0=B(lo,hi);h=B(ml,mh)
 count=0;dep=0
 def sub(M,r,d):
  nonlocal count,dep
  if r.h*M.h//D<h.l or r.l*M.l//D>h.h:return
  r=I(max(r.l,h.l*D//M.h),min(r.h,-((-h.h*D)//M.l)))
  if r.h<r.l:return
  if test(M,r,k,c,j):
   count+=1;dep=max(dep,d);return
  if d>60:raise ArithmeticError(label,M,r)
  if M.h-M.l>=2*(r.h-r.l):
   z=M.mid().l;sub(I(M.l,z),r,d+1);sub(I(z,M.h),r,d+1)
  else:
   z=r.mid().l;sub(M,I(r.l,z),d+1);sub(M,I(z,r.h),d+1)
 sub(lo0,B(.94 if label=="ratio" else .38,1),0)
 print(label,count,dep,flush=True)

def coeff(d,s,alpha,beta,cut):
 return [
  beta*(-s*s+2*d*d*I('2.84')*I('4.12')-I('.000025')*I('3.82')**2)-alpha*cut,
  (beta*(2*s-4)*L0+alpha),
  beta*(1+16*d-6*d*s-2*d*d*I('6.96'))*L0**2,
  -beta*(2*d+16*d*d)*L0**3,
  beta*d*d*L0**4]
for idx,args in enumerate([
 (.025,1.336,.9943,1.46054,13.8271,-1),
 (.025,1.336,0,1.74722,14.3971,-1),
 (.028,1.3024,0,1.66037,8.5058,1)]):
 d,s,a0,beta,k,c=map(I,args)
 f=coeff(d,s,a0,beta,I(1.108));dc=I(0)
 for i in range(790*10,2030*10):
  x=I(i*10**14,(i+1)*10**14)
  assert (sum(t*x**(2*j+2)/(2*j+2) for j,t in enumerate(f))-k*(x-p)+c).l>0
 if idx==2:
  solve('upper-a',.79,2.03,.79,2.03,k,c,I(0))
  solve('upper-b',1.60849,2.03,.79,1.53501,k,c,-pi/5)
 else:
  solve('lower-a',.79,2.002,.79,2.002,k,c,pi/2)
  solve('lower-b',.79,1.60851,.79,2.002,k,c,I(0))
  solve('lower-c',.79,2.002,1.53499,2.002,k,c,I(0))
  if idx==0:
   f=coeff(d,s,a0,beta,I(7.48)/L0);dc=a0
   solve('clip-a',2.002,2.03,.79,2.03,k,c,pi/2)
   solve('clip-c',2.002,2.03,1.53499,2.03,k,c,I(0))



# Original four peaks.
p=I(2); L0=I(1); f=coeff(I('.025'),I('1.336'),I(0),I(1),I(0));dc=I(0)
for k,c in [(I(7),I('.31')),(I('8.5'),I('.58'))]:
 for i in range(9550,24550): 
  x=I(i*10**14,(i+1)*10**14)
  assert (sum(t*x**(2*j+2)/(2*j+2) for j,t in enumerate(f))-k*(x-p)-c).l>0
 solve('low',.955,1.946,.955,2.455,k,-c,I(0))
 solve('high',.955,2.455,1.856,2.455,k,-c,I(0))
for i in range(90,605):
 q=I(i*10**16,(i+1)*10**16)
 for h in range(3):
  r=sum(t*q**(j-h)*(1 if h==0 else j if h==1 else j*(j-1))/(2*j+2) for j,t in enumerate(f) if j>=h)
  assert -[5,3,1][h]*D < r.l<=r.h< [5,3,1][h]*D,(i,h,r)

import numpy as np
from math import comb,lcm
Q0=10**10
# all node bounds absolute error in units 1/Q0
m=np.arange(954,1859,1,dtype=np.int64); M=np.arange(1944,2457,1,dtype=np.int64)
i,j=m[None,:],M[:,None]
y=j*j-i*i
E=np.array([isqrt(int(t)*(Q0//1000)**2) for t in y.ravel()],np.int64).reshape(y.shape)
v=0
for n in range(25,-1,-1):
 v=(v*(j-i))//j + L[n].l*Q0//D
T0=np.array(E.astype(object)*v*1000//(j*Q0),dtype=np.int64)
f0=[Q(t.l,D) for t in f]
assert all(t.l==t.h for t in f)
cs={(a-b,b):r*comb(a,b)/(2000*(a+1)*(2*b+1)*10**(6*a)) for a,r in enumerate(f0) for b in range(a+1)}
d0=lcm(*(r.denominator for r in cs.values()))
Y=y.astype(object)
Z=i.astype(object)**2
A=i*sum(int(c*d0)*Z**a*Y**b for (a,b),c in cs.items())
I0=np.array((A*E+np.minimum(A,0))//d0,dtype=np.int64)
assert abs(I0).max()<50*Q0
def original(mn,ma,r,s,low=False):
 c1,c2=310,580
 # 1000*r_wt, 1000*s_wt; denominator 1000000
 H=1000*(r+s); K=7000*r+8500*s; n=1000000-c1*r-c2*s
 assert 0<=H<=1200000 and 0<=K<=10000000 and n>=0
 cst=n*7853981634
 Z=H*I0-K*(E+1)+(2*K+n)*T0-cst
 P=np.minimum(np.minimum(Z[:-1,:-1],Z[1:,:-1]),np.minimum(Z[:-1,1:],Z[1:,1:]))
 P-=275*Q0
 if low:
  h=P[:,m[1:]<=ma].min(axis=1)
 else:
  P=P[:,m[1:]<=ma]
  h=P[:,m[:P.shape[1]]>=mn].min(axis=1)
 a=(P+h[:,None]).min(axis=0)
 b=(P+P.min(axis=1)[:,None]).min(axis=0)
 return 2*(a+b).min()

row=[(954, 1550, 0, 274), (1550, 1600, 0, 365), (1600, 1630, 0, 389), (1630, 1640, 18, 392), (1640, 1646, 44, 384), (1646, 1652, 69, 376), (1652, 1658, 94, 367), (1658, 1664, 119, 359), (1664, 1670, 150, 347), (1670, 1676, 179, 335), (1676, 1682, 212, 322), (1682, 1688, 239, 311), (1688, 1694, 273, 295), (1694, 1700, 307, 280), (1700, 1706, 338, 267), (1706, 1712, 370, 252), (1712, 1718, 403, 237), (1718, 1724, 433, 223), (1724, 1730, 462, 211), (1730, 1736, 489, 198), (1736, 1742, 521, 183), (1742, 1748, 543, 175), (1748, 1750, 556, 170), (1750, 1770, 628, 135), (1770, 1800, 733, 93), (1800, 1820, 581, 236), (1820, 1840, 523, 330), (1840, 1858, 622, 361)]
assert row[0][0]==954 and row[-1][1]==1858 and all(a[1]==b[0] for a,b in zip(row,row[1:]))
z=max(-original(*args) for args in row)
assert z < 297296*10**10
print(z,Q0*10**6)

# Exclusion of low valleys.
v=original(954,1090,390,150,low=True)
print('lowest-valley exclusion',v,Q0*10**6)
assert v>224*10**12

# Insertion test and the remaining three peaks.
for k,c in [(I(7),I('.73')),(I('8.5'),I('.964')),(I(8),I('.906'))]:
 for i in range(9550,24550):
  x=I(i*10**14,(i+1)*10**14)
  assert (sum(t*x**(2*j+2)/(2*j+2) for j,t in enumerate(f))-k*(x-p)-c).l>0
 solve('low',.955,1.78,.955,2.455,k,-c,I(0))
 solve('high',.955,2.455,1.856,2.455,k,-c,I(0))
 solve('ratio',.955,1.946,.955,2.455,k,-c,I(0))
import numpy as np
from math import comb,lcm
Q0=10**10
# all node bounds absolute error in units 1/Q0
m=np.arange(954,1859,1,dtype=np.int64); M=np.arange(1780,2457,1,dtype=np.int64)
i,j=m[None,:],M[:,None]
y=np.maximum(1,j*j-i*i)
E=np.array([isqrt(int(t)*(Q0//1000)**2) for t in y.ravel()],np.int64).reshape(y.shape)
v=0
for n in range(25,-1,-1):
 v=(v*(j-i))//j + L[n].l*Q0//D
T0=np.array(E.astype(object)*v*1000//(j*Q0),dtype=np.int64)
f0=[Q(t.l,D) for t in f]
assert all(t.l==t.h for t in f)
cs={(a-b,b):r*comb(a,b)/(2000*(a+1)*(2*b+1)*10**(6*a)) for a,r in enumerate(f0) for b in range(a+1)}
d0=lcm(*(r.denominator for r in cs.values()))
Y=y.astype(object)
Z=i.astype(object)**2
A=i*sum(int(c*d0)*Z**a*Y**b for (a,b),c in cs.items())
I0=np.array((A*E+np.minimum(A,0))//d0,dtype=np.int64)

assert np.max(np.abs(I0))<50*Q0 and np.max(np.abs(T0))*5<6*Q0
def bound(mn,ma,r,s,c1=310,c2=580,mode=0):
 # 1000*r_wt, 1000*s_wt; denominator 1000000
 H=1000*(r+s); K=7000*r+8500*s; n=1000000-c1*r-c2*s
 assert 0<=H<=1200000 and 0<=K<=10000000 and n>=0
 cst=n*(10471975512 if mode==2 else 7853981634)
 if mode==2:K=8000*r;assert K<=10000000 and s==0
 Z=H*I0-K*(E+1)+(2*K+n)*T0-cst
 P=np.minimum(np.minimum(Z[:-1,:-1],Z[1:,:-1]),np.minimum(Z[:-1,1:],Z[1:,1:]))
 P-=275*Q0
 P=np.where((M[1:,None]>=1944)|(1000*m[None,:-1]<=940*M[1:,None]),P,10**17)
 P=P[:,m[1:]<=ma] if mode!=1 else P
 h=P[:,m[:P.shape[1]]>=mn].min(axis=1) if mode!=1 else P[:,m[1:]<=ma].min(axis=1)
 a=P+h[:,None]
 b=P+P.min(axis=1)[:,None]
 c=a[M[:-1]>=1944].min(axis=0)
 d=b[M[:-1]>=1944].min(axis=0)
 if mode==2:return 2*(c+P[M[:-1]>=1944].min(axis=0)).min()
 return (c+d).min()+min((a.min(axis=0)+d).min(),(c+b.min(axis=0)).min())


rows1=[(954, 1550, 0, 328), (1550, 1600, 8, 373), (1600, 1630, 79, 358), (1630, 1640, 133, 344), (1640, 1646, 164, 338), (1646, 1652, 197, 330), (1652, 1658, 227, 323), (1658, 1664, 258, 317), (1664, 1670, 285, 313), (1670, 1676, 326, 301), (1676, 1682, 263, 349), (1682, 1688, 293, 336), (1688, 1694, 320, 324), (1694, 1700, 363, 302), (1700, 1706, 399, 285), (1706, 1712, 444, 262), (1712, 1718, 490, 238), (1718, 1724, 526, 219), (1724, 1730, 558, 203), (1730, 1736, 589, 188), (1736, 1742, 616, 175), (1742, 1748, 650, 157), (1748, 1750, 664, 152), (1750, 1770, 693, 137), (1770, 1800, 742, 119), (1800, 1820, 660, 195), (1820, 1840, 523, 330), (1840, 1858, 622, 361)]
rows2=[(954, 1550, 0, 291), (1550, 1600, 53, 298), (1600, 1630, 148, 261), (1630, 1640, 219, 234), (1640, 1646, 251, 220), (1646, 1652, 275, 209), (1652, 1658, 296, 200), (1658, 1664, 322, 188), (1664, 1670, 345, 178), (1670, 1676, 326, 195), (1676, 1682, 352, 181), (1682, 1688, 374, 169), (1688, 1694, 392, 159), (1694, 1700, 414, 146), (1700, 1706, 434, 136), (1706, 1712, 456, 123), (1712, 1718, 475, 113), (1718, 1724, 492, 103), (1724, 1730, 516, 88), (1730, 1736, 530, 81), (1736, 1742, 551, 68), (1742, 1748, 564, 60), (1748, 1750, 572, 57), (1750, 1770, 591, 45), (1770, 1800, 611, 39), (1800, 1820, 494, 140), (1820, 1840, 486, 181), (1840, 1858, 565, 180)]
for row,c1,c2 in [(rows1,310,580),(rows2,730,964)]:
 assert row[0][0]==954 and row[-1][1]==1858 and all(a[1]==b[0] for a,b in zip(row,row[1:]))
 V=max((-int(bound(*r,c1,c2)),r) for r in row)
 print(c1,V,flush=True)
 assert V[0]<(442780 if c1==310 else 350712)*10**10

v=bound(954,1090,350,100,730,964,1)
assert v>44*10**12
print('lower valley',v)
six_rows=[(954,1550,344),(1550,1600,356),(1600,1640,390),(1640,1680,455),(1680,1720,510),(1720,1760,600),(1760,1800,750),(1800,1858,780)]
assert six_rows[0][0]==954 and six_rows[-1][1]==1858 and all(a[1]==b[0] for a,b in zip(six_rows,six_rows[1:]))
z=max(-int(bound(i,j,r,0,906,0,2)) for i,j,r in six_rows)
print('six',z)
assert z<1187541*10**10
