"""Both inequalities for the triangle with the same field."""
if not __debug__: raise RuntimeError("Python assertions required")

from functools import lru_cache
from fixed import D, I, B, pi

from math import comb,factorial
Z=I(0);O=I(1);rt=I(3).sqrt();h=2*pi/(3*rt);a=1/rt;H=2*h
a0=I('1.189');c=I(4)/3+16*rt*pi/27-32*pi*pi/81;g=h;k=4*h/3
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
def dot(t,w):
 return add(mul(t[0],w[0]),mul(t[1],w[1]))
def vec(t,w):
 return (mul(t,w[0]),mul(t,w[1]))
def plus(*args):
 return tuple(add(*x) for x in zip(*args))
one={(0,0):O};x={(1,0):O};y={(0,1):O}
def deriv(f,d):
 return {(i-1+d,j-d):v*(i if d==0 else j) for (i,j),v in f.items() if (i if d==0 else j)>0}
def integ(f):
 return sum(v/(j+1)/(i+j+2) for (i,j),v in f.items())

def shapes(N):
 u=add(x,mul(y,-1));v=y
 def co(Z):
  return add(*(mul((-1)**(i//2)*(pi/3)**i/factorial(i),power(Z,i)) for i in range(0,N+1,2)))
 def si(Z):
  return add(*(mul((-1)**(i//2)*(pi/3)**i/factorial(i),power(Z,i)) for i in range(1,N+1,2)))
 A=add(co(x),mul(rt,si(x)))
 def chop(T):return {k:v for k,v in T.items() if sum(k)<=N}
 ar=chop(mul(I(2)/3,add(mul(A,co(y)),mul(-1,co(mul(2,y))))))
 ai=chop(mul(I(2)/3,add(mul(A,si(y)),si(mul(2,y)))))
 return [ar,ai,u,power(u,2),power(u,3),v,power(v,2),power(v,3),mul(u,v),mul(u,v,v),mul(u,u,v)]
low=[1230,827,-960];high=[3112,-2663,1086]
L=[[2991,-4208],[-4482,6130],[-3740,290]]
J=[[-1893,-3646],[2129,5816],[972,213]]
D0=-rt/3+4*pi/9-a0*rt*h**3/3
D1=1-a0*h**3/6*3
bl=-D1-D0/rt;bh=-2*D0/rt

def sqpoly():
 d=add(one,power(x,2));C=add(one,mul(-1,x,x));S=mul(2,x)
 m=mul(y,C);r=mul(y,S)
 dm=add(m,mul(-h,d));dr=add(y,mul(-H,one))
 d2=power(d,2);dd=power(d,4)
 B=[(d2,{}),(mul(add(mul(2/rt,C),mul(-1/rt,d)),d),mul(2/rt,S,d))]
 B.extend((mul(I(w)/1000,dm,d),{}) for w in low)
 B.extend((mul(I(w)/1000,dr,C,d),mul(I(w)/1000,dr,S,d)) for w in high)
 B.extend(tuple(add(mul(I(v)/1000,dm,d),mul(I(w)/1000,dr,d2)) for v,w in zip(l,b)) for l,b in zip(L,J))
 fs=shapes(23)
 e=I('1e-11')
 def guard(z):return z+I(-e.h,e.h)
 def gram(f):
  return add(*[mul(dot(B[i],B[j]),(1 if i==j else 2)*guard(integ(mul(f[i],f[j])))) for i in range(len(f)) for j in range(i+1)])
 U=gram(fs); V=gram([deriv(t,0) for t in fs]); W=gram([deriv(t,1) for t in fs])
 F=plus(*(vec(guard(integ(t)),b) for t,b in zip(fs,B)),(mul(-a0/3,m,d),mul(-a0/6,r,d)))
 bL=add(mul(bl,d),mul(I('0.446'),dm));bH=add(mul(bh,one),mul(I('-0.084'),dr))
 E=plus(vec(mul(m,r),F),(mul(bH,S,d,d2),mul(add(bL,mul(-1,bH,C)),d,d2)))
 # D0 squared times d^8, whole Pi times m_phys*r_phys*d^8
 z=add(x,mul(-a,one));T={}
 re=O;im=Z
 for j in range(1,6):
  re,im=(re*a-im)/(1+a*a),(im*a+re)/(1+a*a)
  T=add(T,mul(2*(-1)**(j+1)*im/j,power(z,j)))
 T=add(T,mul(-I('.5'),power(z,6)))
 P=add(mul(m,m,r,r,U),mul(-1,r,r,V,d2),mul(-1,m,m,W,d2),mul(-2,dot(E,E)),
   mul(m,r,d,dd,add(mul(-k,r),mul(2*k*pi/3,d),mul(2*k-c,T,d))))
 P=add(P,mul(-I('0.001'),m,r,dd,add(power(dm,2),mul(power(dr,2),d2))))
 return P

def translate(P):
 f={}
 for (i,j),v in P.items():
  for k in range(i+1):
   w=v*comb(i,k)*a**(i-k)
   for l in range(j+1):
    f[k,l]=f.get((k,l),Z)+w*comb(j,l)*H**(j-l)
 for t in [(0,0),(0,1),(1,0)]:
  assert f[t].l<=0<=f[t].h
  f[t]=Z
 return f
def hdec(f):
 A={}; B0={};C={}
 for (i,j),w in f.items():
  if i+j<2:continue
  v=w/((i+j)*(i+j-1))
  if i>1:A[i-2,j]=v*i*(i-1)
  if i*j:B0[i-1,j-1]=v*i*j
  if j>1:C[i,j-2]=v*j*(j-1)
 return A,B0,C

def val2(A,X,Y):
 h0=Z
 for i in range(max(i for i,j in A),-1,-1):
  w=Z
  for j in range(6,-1,-1):w=w*Y+A.get((i,j),Z)
  h0=h0*X+w
 return h0
def certify(P):
 assert all(i<=21 and j<=6 for i,j in P)
 f=translate(P)
 AA,BB,CC=hdec(f)
 # compress [0,1]^2 via tensor Bernstein
 X=B('.151','.67')-a;Y=B('1.9449','2.455')-H
 def bmat(z,n):
  l=I(z.l,z.l);d=I(z.h-z.l,z.h-z.l)
  return [[sum(l**(i-j)*d**j*comb(i,j)*comb(k,j)/comb(n,j) for j in range(min(i,k)+1)) for i in range(n+1)] for k in range(n+1)]
 U=bmat(X,21);V=bmat(Y,6)
 T=[[sum(u[i]*f.get((i,j),Z) for i in range(22)) for j in range(7)] for u in U]
 W=[[sum(t[j]*v[j] for j in range(7)) for v in V] for t in T]
 def halves(L):
  u=[];v=[]
  while L:
   u.append(L[0]);v.append(L[-1]);L=[(a+b)/2 for a,b in zip(L,L[1:])]
  return u,v[::-1]
 def split(A,mode):
  if mode==0:A=list(zip(*A))
  L,R=zip(*(halves(x) for x in A))
  if mode==0:L,R=list(zip(*L)),list(zip(*R))
  return L,R
 cnt=[0,0,0]
 def sub(A,x,y,r=0):
  cnt[2]=max(cnt[2],r)
  if min(t.l for u in A for t in u)>0:
   cnt[0]+=1;return
  l=I(min(x[0]//x[2],0),max(-(-x[1]//x[2]),0));h=I(min(y[0]//y[2],0),max(-(-y[1]//y[2]),0))
  aa=val2(AA,l,h);bb=val2(BB,l,h);cc=val2(CC,l,h)
  if aa.l>0 and (aa*cc-bb*bb).l>0:
   cnt[1]+=1;return
  xl0=I(x[0]//x[2],-(-x[1]//x[2]))+a;yl0=I(y[0]//y[2],-(-y[1]//y[2]))+H
  ml0=yl0*(1-xl0**2)/(1+xl0**2)
  if ml0.l>(I('1.5350001')*g).h or ml0.h<(I('.789999')*g).l:return
  assert r<44,(l,h,ml0)
  if r%2:
   L,R=split(A,1);p,q,d=y;w=p+q
   sub(L,x,(2*p,w,2*d),r+1);sub(R,x,(w,2*q,2*d),r+1)
  else:
   L,R=split(A,0);p,q,d=x;w=p+q
   sub(L,(2*p,w,2*d),y,r+1);sub(R,(w,2*q,2*d),y,r+1)
 sub(W,(X.l,X.h,1),(Y.l,Y.h,1))
 print(cnt)
certify(sqpoly())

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
def lagpoly(N=11):
 d=add(one,power(x,2));C=add(one,mul(-1,x,x));S=mul(2,x)
 m=mul(y,C);r=mul(y,S)
 dm=add(m,mul(-h,d));dr=add(y,mul(-H,one))
 d2=power(d,2);dd=power(d,4)
 B=[(d2,{}),(mul(add(mul(2/rt,C),mul(-1/rt,d)),d),mul(2/rt,S,d))]
 B.extend((mul(I(w)/1000,dm,d),{}) for w in low)
 B.extend((mul(I(w)/1000,dr,C,d),mul(I(w)/1000,dr,S,d)) for w in high)
 B.extend(tuple(add(mul(I(v)/1000,dm,d),mul(I(w)/1000,dr,d2)) for v,w in zip(l,b)) for l,b in zip(L,J))

 bL=add(mul(bl,d),mul(I('0.446'),dm))
 B=[tuple(lift(t) for t in v) for v in B];d,C,S,m,r,d2,dd,bL=map(lift,[d,C,S,m,r,d2,dd,bL])
 R=add(mm(m,m),mm(r,r,r3,r3))
 AA={};WW=({},{});BB={}
 U=[({}, {}) for j in range(N+1)]
 E=[({}, {}) for j in range(N+1)]
 for (P,Q0),f in zip(B,shapes(N)):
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
 J0=mm(d,p,add(mm(R,add(AA,mm(2*k-c,d6))),mm(-2,d3(G,G))))
 Z0=mm(d,d2,R,BB)
 W0=mm(k,m,d6,p,R)

 P=lift(sqpoly())
 f0=mm(y3,y3,I('0.078'))
 return add(mm(R,d,C,S,P),mm(f0,J0)),mm(f0,Z0),mm(f0,W0)

import numpy as np
grid=60000
def bmat(z,n):
 l=I(z.l,z.l);d=I(z.h-z.l,z.h-z.l)
 return [[sum(l**(i-j)*d**j*comb(i,j)*comb(k,j)/comb(n,j) for j in range(min(i,k)+1)) for i in range(n+1)] for k in range(n+1)]
def start(N=15):
 Fs=lagpoly(N)
 dims=tuple(max(t[i] for f in Fs for t in f)+1 for i in range(3))
 W=np.empty((3,)+dims,dtype=object)
 W.fill(Z)
 for j,f in enumerate(Fs):
  for key,v in f.items():W[(j,)+key]=v
 bounds=[B('.151','.67'),B('1.9449','2.455'),B(0,1)]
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
def check(T,bounds):
 count=[0,0,0,0,0]
 assert int(np.max(np.abs(T)))*2**(max(T.shape)-1)<2**63-1
 assert int(np.max(np.abs(T)))*10*grid < 2**63-1
 def sub(A,box,r=0):
  z,M,y=map(interval,box)
  m=M*(1-z*z)/(1+z*z)
  if m.l>I('1.857').h or m.h<I('.955').l:
   count[4]+=1;return
  t=2*z/(1-z*z);q=I('0.0782');Y=t*y
  v=-grid
  if y.l>0:
   u=(t*(1-y)*(Y-q)-((1+q*q).sqrt()-1)*(1+Y*Y))/(Y*(t*(1-y)+q*(1+t*Y)))
   v=max(v,u.l*grid//D);assert v<=grid
  U=I(v)/grid;X=I(Y.h,Y.h)**2
  F=1+X*(1-U)/(((1+X)*(1+X*U*U)).sqrt()+1+X*U)
  f=-(-F.h*grid//D);assert 0<f<8*grid
  branch=A[0]*grid+abs(v)*A[1 if v>=0 else 2]+f*A[3]
  if branch.min()>grid**2*1500//1000000:
   count[0]+=1;count[1]=max(count[1],r);return
  assert r<39,(z,M,y,branch.min()/grid**2)
  k=0 if 3*(z.h-z.l)>y.h-y.l else 2
  if M.h-M.l>max(3*(z.h-z.l),y.h-y.l):k=1
  count[2+int(k==1)]+=1
  p0,q0,d0=box[k]
  L,R=submat(A,k)
  for V0,b0 in [(L,(2*p0,p0+q0,2*d0)),(R,(p0+q0,2*q0,2*d0))]:
   f=list(box);f[k]=b0;sub(V0,f,r+1)
 sub(T,[(b.l,b.h,1) for b in bounds])
 print('leaves',count,flush=True)
check(*start(17))
