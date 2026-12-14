"""The inserted-sector density on each of three clipping intervals."""
if not __debug__: raise RuntimeError("Python assertions required")

from functools import lru_cache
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

def plus(*args):
 return tuple(add(*x) for x in zip(*args))
one={(0,0):O};x={(1,0):O};y={(0,1):O}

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

def mm(*args):
 res={(0,0,0):O}
 for t in args:
  if type(t)!=dict:t={(0,0,0):t}
  out={}
  for (i,j,k),v in res.items():
   for (l,m,n),w in t.items():
    e=(i+l,j+m,k+n)
    out[e]=out.get(e,Z)+v*w
  res=out
 return res
def v3(t,w):return (mm(t,w[0]),mm(t,w[1]))
def d3(t,w):return add(mm(t[0],w[0]),mm(t[1],w[1]))
def int3(t):return {(i,j,k+1):v/(k+1) for (i,j,k),v in t.items()}
def lift(f):return {(i,j,0):v for (i,j),v in f.items()}
one3=lift(one);x3=lift(x);y3=lift(y);r3={(0,0,1):O}
def lagpoly(N=11,X=0,bubble=0):
 d=add(one,power(x,2));C=add(one,mul(-1,x,x));S=mul(2,x)
 m=mul(y,C);r=mul(y,S)
 dm=add(m,mul(-h,d));dr=add(y,mul(-H,one))
 d2=power(d,2);dd=power(d,4)
 B=[(d2,{}),(mul(add(mul(rt,C),mul(-1,d)),d),mul(rt,S,d))]
 B.extend((mul(I(w)/1000,dm,d),{}) for w in low)
 B.extend((mul(I(w)/1000,dr,C,d),mul(I(w)/1000,dr,S,d)) for w in high)
 B.extend(tuple(add(mul(I(v)/1000,dm,d),mul(I(w)/1000,dr,d2)) for v,w in zip(l,b)) for l,b in zip(L,J))

 bL=add(mul(bl,d),mul(I('.586'),dm))
 cq=add(y,mul(I('-1.85'),one))
 pc=mul(I('-.18'),d) if bubble==0 else mul(I('.15'),d) if bubble==2 else add(m,mul(I('-1.58'),d))
 adj=[['-.4','1.3','.8','.31','2.5','-2.2'],['.52','-2','-.9','-.26','-2.5','2.2'],['.53','-1.25','-1.4','-.13','-1.5','1.3']]
 def cpol(v):b0,b1,b2=map(I,v);return add(mul(b0,d2),mul(b1,pc,d),mul(b2,cq,d2))
 for j,v in enumerate(adj):B[8+j]=plus(B[8+j],(cpol(v[:3]),cpol(v[3:])))
 for j,(l0,l1) in enumerate([('-.04',0),('.5','-2'),('-.33','1.2')]):
  u0=mul(add(mul(I(l0),one),mul(I(l1),cq)),d)
  B[5+j]=plus(B[5+j],(mul(C,u0),mul(S,u0)))
 B=[tuple(lift(t) for t in v) for v in B];d,C,S,m,r,d2,dd,bL=map(lift,[d,C,S,m,r,d2,dd,bL])
 R=add(mm(m,m),mm(r,r,r3,r3))
 AA={};WW=({},{});BB={}
 U=[({}, {}) for j in range(N+1)]
 E=[({}, {}) for j in range(N+1)]
 fs=shapes(N)
 for (P,Q0),f in zip(B,fs):
  for (a1,b),v in f.items():
   j=a1+b;term=v3(v,(P,Q0))
   V=v3({(0,0,b):O},term);U[j]=plus(U[j],V)
   if a1:E[j]=plus(E[j],v3(mm(-a1,S,S,{(0,0,b+1):O}),term))
   if b:E[j]=plus(E[j],v3(mm(b,C,C,{(0,0,b-1):O}),term))
   E[j]=plus(E[j],v3(mm(C,S),(V[1],mm(-1,V[0]))))
 for j in range(1,N+1):
  WW=plus(WW,v3(O/(j+2),U[j]))
  for l in range(1,j+1):
   v=O if j==l else I(2)
   P=d3(U[j],U[l])
   AA=add(AA,mm(v,P,add(mm(R,O/(j+l+2)),mm(-I(j*l+1)/(j+l),d2))))
   BB=add(BB,mm(v/(j+l),d3(E[j],E[l])))
 WW=plus(WW,v3(mm(-a0/3,d),(m,mm(r,r3))))
 G=plus(v3(R,WW),(add(mm(d,d2,bL),mm(m,r,int3(WW[1]))),mm(-1,m,r,int3(WW[0]))))
 p=mm(C,C,S,S);d6=mm(dd,d2)
 J0=mm(d,p,add(mm(R,add(AA,mm(2*h-c-I('.080005'),d6))),mm(-2,d3(G,G))))
 Z0=mm(d,d2,R,BB)
 W0=mm(h,m,d6,p,R)
 return J0,Z0,W0

import numpy as np
grid=10**5
def bmat(z,n):
 l=I(z.l,z.l);d=I(z.h-z.l,z.h-z.l)
 return [[sum(l**(i-j)*d**j*comb(i,j)*comb(k,j)/comb(n,j) for j in range(min(i,k)+1)) for i in range(n+1)] for k in range(n+1)]
def start(N,X,bubble):
 Fs=lagpoly(N,X,bubble)
 dims=tuple(max(t[i] for f in Fs for t in f)+1 for i in range(3))
 W=np.empty((3,)+dims,dtype=object)
 W.fill(Z)
 for j,f in enumerate(Fs):
  for key,v in f.items():W[(j,)+key]=v
 bounds=[B('.175','.532'),B('1.78','1.946'),B(0,1)]
 for k in [2,1,0]:
  A=np.array(bmat(bounds[k],dims[k]-1),dtype=object)
  W=np.moveaxis(np.moveaxis(W,k+1,-1)@A.T,-1,k+1)
 vals=np.stack((W[0],W[1],-W[1],-W[2]))
 raw=[int(t.l*grid//D) for t in vals.flat]
 # Bound absolute values before the signed 64-bit conversion.
 assert max(map(abs,raw))<2**63
 T=np.array(raw,dtype=np.int64).reshape(vals.shape)
 print('coeff',T.shape,np.max(np.abs(T)),flush=True)
 return T,bounds

@lru_cache(None)
def smat(d):return np.array([[comb(i,j) if j<=i else 0 for j in range(d)] for i in range(d)],dtype=np.int64)
def submat(W,k):
 V=np.moveaxis(W,k+1,-1);S=smat(V.shape[-1]);idx=np.arange(len(S))
 A=(V@S.T)>>idx;B=((V[...,::-1]@S.T)>>idx)[...,::-1]
 return np.moveaxis(A,-1,k+1),np.moveaxis(B,-1,k+1)
def interval(b):p,q,d=b;return I(p//d,-(-q//d))
def check(T,bounds,bubble):
 count=[0,0,0,0,0]
 assert int(np.max(np.abs(T)))*2**(max(T.shape)-1)<2**63-1
 assert int(np.max(np.abs(T)))*10*grid < 2**63-1
 def sub(A,box,r=0):
  z,M,y=map(interval,box)
  m=M*(1-z*z)/(1+z*z)
  if m.l>I(['1.40','1.73','1.857'][bubble]).h or m.h<I(['1.09','1.40','1.73'][bubble]).l or ((1-z*z)/(1+z*z)).l>I('.94').h:
   count[4]+=1;return
  t=2*z/(1-z*z);q=I('.383');Y=t*y
  v=-grid
  if y.l>0:
   u=(t*(1-y)*(Y-q)-((1+q*q).sqrt()-1)*(1+Y*Y))/(Y*(t*(1-y)+q*(1+t*Y)))
   v=max(v,u.l*grid//D);assert v<=grid
  U=I(v)/grid;X=I(Y.h,Y.h)**2
  F=1+X*(1-U)/(((1+X)*(1+X*U*U)).sqrt()+1+X*U)
  f=-(-F.h*grid//D);assert 0<f<8*grid
  branch=A[0]*grid+abs(v)*A[1 if v>=0 else 2]+f*A[3]
  if branch.min()>0:
   count[0]+=1;count[1]=max(count[1],r);return
  assert r<38,(z,M,y,branch.min()/grid**2)
  k=0 if 3*(z.h-z.l)>y.h-y.l else 2
  if M.h-M.l>4*max(3*(z.h-z.l),y.h-y.l):k=1
  count[2+int(k==1)]+=1
  p0,q0,d0=box[k]
  L,R=submat(A,k)
  for V0,b0 in [(L,(2*p0,p0+q0,2*d0)),(R,(p0+q0,2*q0,2*d0))]:
   f=list(box);f[k]=b0;sub(V0,f,r+1)
 sub(T,[(b.l,b.h,1) for b in bounds])
 print('leaves',count,flush=True)

for part in range(3):check(*start(15,0,part),part)
