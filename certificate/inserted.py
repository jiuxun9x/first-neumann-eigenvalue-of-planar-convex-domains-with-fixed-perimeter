"""Four-peak cycle with one inserted maximum."""
if not __debug__: raise RuntimeError("Python assertions required")
from math import isqrt

from fixed import D, I, B, pi

from math import comb,factorial
Z=I(0);O=I(1);h=pi/2;rt=I(2).sqrt();a=rt-1;H=rt*h
a0=I('.749');c=pi-1-pi*pi/4
def add(*args):
 out={}
 for t in args:
  for key,v in t.items():out[key]=out.get(key,Z)+v
 return out
def mul(*args):
 res={(0,0):O}
 for t in args:
  if type(t)!=dict:t={(0,0):t}
  out={}
  for (i,j),v in res.items():
   for (k,l),w in t.items():
    e=(i+k,j+l)
    out[e]=out.get(e,Z)+v*w
  res=out
 return res
def power(x,r):
 return mul(*([x]*r))

one={(0,0):O};x={(1,0):O};y={(0,1):O}
def deriv(f,d):
 return {(i-1+d,j-d):v*(i if d==0 else j) for (i,j),v in f.items() if (i if d==0 else j)>0}
def integ(f):
 return sum(v/(j+1)/(i+j+2) for (i,j),v in f.items())
def shapes(N):
 u=add(x,mul(y,-1));v=y
 a,b=[{((i if j==0 else 0),(i if j==1 else 0)):(-1)**(i//2)*h**i/factorial(i) for i in range(1,N+1,2)} for j in [0,1]]
 return [a,b,u,power(u,2),power(u,3),v,power(v,2),power(v,3),mul(u,v),mul(u,v,v),mul(u,u,v)]
low=[861,667,-749];high=[745,2530,-1935]
L=[(443,-1727),(-563,1395),(-931,1033)]
J=[(-365,2001),(544,-1425),(1107,-973)]
D0=1-a0*h**3/3
D1=h-1-a0*h**3/6
bl=-D1-D0; bh=-D0*rt

import numpy as np
D2=10**7
assert D%D2==0
def amax(l,h):return max(abs(int(np.min(l))),abs(int(np.max(h))))
class R:
 __slots__=('l','h')
 def __init__(a,x,y=None):
  if y is not None:
   a.l=x;a.h=y
   assert amax(a.l,a.h)<10**12
  elif type(x)==R:a.l=x.l;a.h=x.h
  else:
   x=I(x);d=D//D2
   a.l=x.l//d;a.h=-(-x.h//d)
 def __add__(a,b):
  if type(b)!=R:b=R(b)
  return R(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return R(-a.h,-a.l)
 def __sub__(a,b):return a+-b
 def __rsub__(a,b):return -a+b
 def __mul__(a,b):
  if type(b)!=R:b=R(b)
  assert amax(a.l,a.h)*amax(b.l,b.h)<2**63
  p=a.l*b.l;q=a.l*b.h;r=a.h*b.l;s=a.h*b.h
  lo=np.minimum(np.minimum(p,q),np.minimum(r,s));hi=np.maximum(np.maximum(p,q),np.maximum(r,s))
  return R(lo//D2,-(-hi//D2))
 __rmul__=__mul__
 def inv(a):
  assert np.min(a.l)>0
  return R(D2*D2//a.h,-(-D2*D2//a.l))
 def __truediv__(a,b):return a*R(b).inv()
 def __rtruediv__(a,b):return b*a.inv()
 def sqr(a):
  assert amax(a.l,a.h)**2<2**63
  u=a.l*a.l;v=a.h*a.h
  return R(np.where((a.l<=0)&(a.h>=0),0,np.minimum(u,v))//D2,-(-np.maximum(u,v)//D2))
 def sqrt(a):
  assert np.min(a.l)>=0
  def s(t):return np.array([isqrt(int(x)*D2) for x in t.ravel()],np.int64).reshape(t.shape)
  return R(s(a.l),s(a.h)+1)
class Jet:
 __slots__=('a','b','c')
 def __init__(u,p,q=0,r=0):u.a=R(p);u.b=R(q);u.c=R(r)
 def __add__(u,v):
  if type(v)!=Jet:v=Jet(v)
  return Jet(u.a+v.a,u.b+v.b,u.c+v.c)
 __radd__=__add__
 def __neg__(u):return Jet(-u.a,-u.b,-u.c)
 def __sub__(u,v):return u+-v
 def __rsub__(u,v):return -u+v
 def __mul__(u,v):
  if type(v)!=Jet:return Jet(u.a*v,u.b*v,u.c*v)
  return Jet(u.a*v.a,u.b*v.a+u.a*v.b,u.c*v.a+2*u.b*v.b+u.a*v.c)
 __rmul__=__mul__
 def inv(u):
  a=u.a.inv();b=-u.b*a*a;c=-(u.c*a+2*u.b*b)*a
  return Jet(a,b,c)
 def __truediv__(u,v):return u*v.inv()
 def __rtruediv__(u,v):return u.inv()*v
 def sqr(u):return Jet(u.a.sqr(),2*u.a*u.b,2*(u.b.sqr()+u.a*u.c))
 def sqrt(u):
  a=u.a.sqrt();b=u.b/(2*a);c=(u.c-2*b.sqr())/(2*a)
  return Jet(a,b,c)
guard=I(-10**21,10**21)
fs=shapes(35)
avg=[R(integ(w)+guard) for w in fs]
def gram0(fs):
 return [[R((2 if i!=j else 1)*(integ(mul(fs[i],fs[j]))+guard)) for j in range(i+1)] for i in range(11)]
grams=[gram0(fs),gram0([deriv(w,0) for w in fs]),gram0([deriv(w,1) for w in fs])]
def pure(m,M,l,t,xval,C):
 a=m/M;b=l/M;p=m-R(h);q=M-R(H)
 zero=m*0
 d=[(zero+1,zero),(a*R(rt)-1,b*R(rt))]
 d.extend((p*R(I(j)/1000),zero) for j in low)
 d.extend((a*q*R(I(j)/1000),b*q*R(I(j)/1000)) for j in high)
 for r,s in zip(L,J):
  d.append(tuple(p*R(I(v)/1000)+q*R(I(w)/1000) for v,w in zip(r,s)))
 C0=C if C<2 else 0
 for j,w in [(5,xval),(8,R('.28')*C0),(9,R('-.20')*C0),(10,R('.06')*C0)]:
  u,v=d[j];d[j]=(u-b*w,v+a*w)
 if C>=2:
  p0=m-R('1.58') if C==3 else zero+R('-.18' if C==2 else '.15')
  q0=M-R('1.85')
  al=[(p0*R('1.3')+q0*R('.8')-R('.4'),p0*R('2.5')-q0*R('2.2')+R('.31')),
      (-p0*2-q0*R('.9')+R('.52'),-p0*R('2.5')+q0*R('2.2')-R('.26')),
      (-p0*R('1.25')-q0*R('1.4')+R('.53'),-p0*R('1.5')+q0*R('1.3')-R('.13'))]
  for j,(f,g) in enumerate(al,8):
   u,v=d[j];d[j]=(u+f,v+g)
  for j,w in enumerate([zero-R('.04'),-2*q0+R('.5'),q0*R('1.2')-R('.33')],5):
   u,v=d[j];d[j]=(u+a*w,v+b*w)
 G=[zero,zero,zero]
 for i,(u,v) in enumerate(d):
  for j in range(i+1):
   r,s=d[j]
   c=u*r+v*s if i!=j else u.sqr()+v.sqr()
   for n in range(3):G[n]=G[n]+c*grams[n][i][j]
 A=m*l;bh0=q*R('-.092')+R(bh);bl0=p*R('.586')+R(bl)
 if C>=2:bh0=bh0+q0*R('.185')-R('.08')
 X=A*(sum(u*r for (u,v),r in zip(d,avg))-m*R(a0/3))+bh0*b
 Y=A*(sum(v*r for (u,v),r in zip(d,avg))-l*R(a0/6))+bl0-bh0*a
 return A*G[0]-l/m*G[1]-m/l*G[2]-2*(X.sqr()+Y.sqr())/A - l*R(h)+(t-R(pi/4))*R(1+h*h)+R(h*h)
def grids(dt):
 m=np.r_[np.arange(1090,1400,dt,dtype=np.int64),np.arange(1400,1730,dt,dtype=np.int64),np.arange(1730,1857,dt,dtype=np.int64),1857]
 M=np.r_[np.arange(1944,2455,dt,dtype=np.int64),2455]
 return m,M
def curv(dt,mode,C,xv):
 m,M=grids(dt)
 x=R(m[:-1][None,:]*(D2//1000),m[1:][None,:]*(D2//1000))
 y=R(M[:-1,None]*(D2//1000),M[1:,None]*(D2//1000))
 u=Jet(x,1-mode); v=Jet(y,mode)
 l=(v.sqr()-u.sqr()).sqrt()
 t=Jet(0,0,(-u.a/(l.a*l.a*l.a)-(u.a/(v.a.sqr()*l.a) if mode else 0)))
 mat=pure(u,v,l,t,xv,C).c.h
 use=(4*y.l*y.l<=5*x.h*x.h) if C else (4*y.h*y.h>=5*x.l*x.l)
 val=np.where(use,mat,-1)
 j,i=np.unravel_index(val.argmax(),val.shape)
 assert val.max() < (100 if C else 20)*D2
 return int(val.max())

def press(m,M,l,t):
 d=I('.025');s=I('1.336')
 f=[-s*s+2*d*d*I('2.84')*I('4.12')-I('.000025')*I('3.82')**2,2*s-4,1+16*d-6*d*s-2*d*d*I('6.96'),-2*d-16*d*d,d*d]
 x=[m*0+1];y=[m*0+1]; z=m.sqr();w=M.sqr()-z
 for i in range(4):x.append(x[-1]*z);y.append(y[-1]*w)
 I0=m*l*sum(x[j-b]*y[b]*R(g*comb(j,b)/(2*j+2)/(2*b+1)) for j,g in enumerate(f) for b in range(j+1))
 return I0+(2*t-l)*7,I0+(2*t-l)*R('8.5'),t-R(pi/4)
def testpress(dt,mode):
 m,M=grids(dt)
 x=R(m[:-1][None,:]*(D2//1000),m[1:][None,:]*(D2//1000))
 y=R(M[:-1,None]*(D2//1000),M[1:,None]*(D2//1000))
 u=Jet(x,1-mode);v=Jet(y,mode)
 l=(v.sqr()-u.sqr()).sqrt()
 t=Jet(0,0,-u.a/(l.a*l.a*l.a)-(u.a/(v.a.sqr()*l.a) if mode else 0))
 F=press(u,v,l,t)
 assert F[0].c.h.max()<26*D2 and F[1].c.h.max()<26*D2 and F[2].c.l.min()>-11*D2

def corners(A):
 return np.minimum(np.minimum(A[1:,1:],A[:-1,1:]),np.minimum(A[1:,:-1],A[:-1,:-1]))
def table():
 m,M=grids(4)
 n=m[None,:]*(D2//1000);N=M[:,None]*(D2//1000)
 u=R(n,n);v=R(N,N)
 l=(v.sqr()-u.sqr()).sqrt()
 z=1-u/v
 ts=[I(1)]
 for j in range(1,28):ts.append(ts[-1]*j/(2*j+1))
 b=R(0,1)
 for r in ts[::-1]:b=z*b+R(r)
 t=l/v*b
 p7,p8,ang=press(u,v,l,t)
 assert max(amax(r.l,r.h) for r in (p7,p8,ang))<50*D2
 use1=4*N[:-1]*N[:-1]<=5*n[:,1:]*n[:,1:]
 use0=4*N[1:]*N[1:]>=5*n[:,:-1]*n[:,:-1]
 Z0=[]
 for j in range(-16,17,4):
  xv=R(I(j)/100)
  a0=pure(u,v,l,t,xv,0).l
  a1=pure(u,v,l,t,xv,1).l
  assert amax(a0,a1)<50*D2 and np.abs(a0).max()<50*D2 and np.abs(a1).max()<50*D2
  Z0.append((a0,a1))
 return Z0,p7.l,p8.l,ang.h,use0,use1
def regular(inp,r,s,c,fee):
 Z0,p7,p8,T,use0,use1=inp
 # In this branch take a corner minimum only after adding the price.
 A=(r*p7+s*p8-c*T)//10000
 Y=[]
 for b0,b1 in Z0:
  a0=corners(b0+A)-800-fee
  a1=corners(b1+A)-4000-fee
  out=np.minimum(np.where(use0,a0,10**10),np.where(use1,a1,10**10))
  assert np.max(abs(out))<50*D2
  Y.append(out)
 W=np.full((Y[0].shape[0],Y[0].shape[1],Y[0].shape[1]),-10**10,np.int64)
 for A,B0 in zip(Y,Y[::-1]):
  np.maximum(W,A[:,:,None]+B0[:,None,:],out=W)

 return W.min(axis=0)

def weakgrid(dt):
 m,_=grids(dt)
 M=np.r_[np.arange(1780,1946,dt,dtype=np.int64),1946]
 return m,M
def weak(dt=4,only=False):
 m,M=weakgrid(dt)
 i0,j0=np.where(100*m[None,:-1]<=94*M[1:,None])
 mat=np.full((len(M)-1,len(m)-1),10**10,np.int64)
 zones=[]
 for C,want in [(2,m[j0]<1400),(3,(m[j0]>=1400)&(m[j0]<1730)),(4,m[j0]>=1730)]:
  i,j=i0[want],j0[want]
  x=R(m[j]*(D2//1000),m[j+1]*(D2//1000))
  y=R(M[i]*(D2//1000),M[i+1]*(D2//1000))
  if only:
   for mode in (0,1):
    u=Jet(x,1-mode);v=Jet(y,mode)
    l=(v.sqr()-u.sqr()).sqrt()
    t=Jet(0,0,-u.a/(l.a*l.a*l.a)-(u.a/(v.a.sqr()*l.a) if mode else 0))
    F=press(u,v,l,t)
    R0=pure(u,v,l,t,R(0),C).c.h
    assert R0.max()<115*D2 and F[0].c.h.max()<30*D2 and F[1].c.h.max()<30*D2 and F[2].c.l.min()>-11*D2
    print('d2',C,mode,int(R0.max()),int(F[0].c.h.max()),int(F[1].c.h.max()),int(F[2].c.l.min()),flush=True)
   continue
  for ix,iy in [(x.l,y.l),(x.l,y.h),(x.h,y.l),(x.h,y.h)]:
   u=R(ix,ix);v=R(iy,iy)
   l=(v.sqr()-u.sqr()).sqrt()
   z=1-u/v
   ts=[I(1)]
   for a in range(1,28):ts.append(ts[-1]*a/(2*a+1))
   b=R(0,1)
   for r in ts[::-1]:b=z*b+R(r)
   t=l/v*b
   w=pure(u,v,l,t,R(0),C)
   g,h,tau=press(u,v,l,t)
   assert max(amax(r.l,r.h) for r in (w,g,h,tau))<50*D2
   zones.append((i,j,w.l,g.l,h.l,tau.h))
 return mat,zones

# Each row fixes the largest valley window in thousandths and two
# nonnegative weights in ten-thousandths. Both endpoints are included.
rows=[(1090,1612,0,330), (1612,1660,137,466), (1660,1700,640,270),
      (1700,1762,440,545), (1762,1857,1093,581)]
def audit():
 weak(8,True)
 for mode in (0,1):testpress(8,mode)
 for C in (0,1):print('d2std',C,max(curv(8,i,C,R(I(j)/100)) for i in (0,1) for j in range(-16,17,4)),flush=True)
def dp():
 assert 118*19+121*10-(351-239)*3>351*8
 T=table()
 Y,zones=weak()
 m,M=grids(4)

 for lo,hi,r,s in rows:
  c=(800000+730*r+964*s)//1000
  fee=(40*(30*(r+s)+11*c)+9999)//10000
  F=regular(T,r,s,c,fee)
  Z=Y.copy()
  for i,j,t,a,b,v in zones:
   Z[i,j]=np.minimum(Z[i,j],t+(r*a+s*b-c*v)//10000-4600-fee)
  G=(Z[:,:,None]+Z[:,None,:]).min(axis=0)
  n=np.searchsorted(m,hi,'left');n=min(n,len(m)-1)
  F=F[:n,:n];G=G[:n,:n]
  H=(F[:,None,:]+F[None,:,:]).min(axis=2)
  J=(G[:,None,:]+F[None,:,:]).min(axis=2)
  J0=J+H
  i=max(0,np.searchsorted(m,lo,'right')-1)
  out=min(J0[i:,:].min(),J0[:,i:].min())
  print(lo,hi,out,flush=True)
  assert out=={1090:219620,1612:35474,1660:41720,1700:154749,1762:75843}[lo]>0
  assert lo in m and hi in m
assert rows[0][0]==1090 and rows[-1][1]==1857 and all(y[0]==x[1] for x,y in zip(rows,rows[1:]))
assert all(0<=r<=2000 and 0<=s<=2000 for _,_,r,s in rows)
audit()
dp()
