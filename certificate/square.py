"""Strict pure-sector inequality near the square."""
if not __debug__: raise RuntimeError("Python assertions required")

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
 a,b=[{((i if j==0 else 0),(i if j==1 else 0)):(-1)**(i//2)*h**i/factorial(i) for i in range(1,N+1,2)} for j in [0,1]]
 return [a,b,u,power(u,2),power(u,3),v,power(v,2),power(v,3),mul(u,v),mul(u,v,v),mul(u,u,v)]
low=[861,667,-749];high=[745,2530,-1935]
L=[(443,-1727),(-563,1395),(-931,1033)]
J=[(-365,2001),(544,-1425),(1107,-973)]
D0=1-a0*h**3/3
D1=h-1-a0*h**3/6
bl=-D1-D0; bh=-D0*rt

def sqpoly():
 d=add(one,power(x,2));C=add(one,mul(-1,x,x));S=mul(2,x)
 m=mul(y,C);r=mul(y,S)
 dm=add(m,mul(-h,d));dr=add(y,mul(-H,one))
 d2=power(d,2);dd=power(d,4)
 B=[(d2,{}),(mul(add(mul(rt,C),mul(-1,d)),d),mul(rt,S,d))]
 B.extend((mul(I(w)/1000,dm,d),{}) for w in low)
 B.extend((mul(I(w)/1000,dr,C,d),mul(I(w)/1000,dr,S,d)) for w in high)
 B.extend(tuple(add(mul(I(v)/1000,dm,d),mul(I(w)/1000,dr,d2)) for v,w in zip(l,b)) for l,b in zip(L,J))
 fs=shapes(35)
 e=I('1e-31')
 def guard(z):return z+I(-e.h,e.h)
 def gram(f):
  return add(*[mul(dot(B[i],B[j]),(1 if i==j else 2)*guard(integ(mul(f[i],f[j])))) for i in range(len(f)) for j in range(i+1)])
 U=gram(fs); V=gram([deriv(t,0) for t in fs]); W=gram([deriv(t,1) for t in fs])
 F=plus(*(vec(guard(integ(t)),b) for t,b in zip(fs,B)),(mul(-a0/3,m,d),mul(-a0/6,r,d)))
 bL=add(mul(bl,d),mul(I('.586'),dm));bH=add(mul(bh,one),mul(-I('.092'),dr))
 E=plus(vec(mul(m,r),F),(mul(bH,S,d,d2),mul(add(bL,mul(-1,bH,C)),d,d2)))
 # D0 squared times d^8, whole Pi times m_phys*r_phys*d^8
 z=add(x,mul(-a,one));T={}
 re=O;im=Z
 for j in range(1,6):
  re,im=(re*a-im)/(1+a*a),(im*a+re)/(1+a*a)
  T=add(T,mul(2*(-1)**(j+1)*im/j,power(z,j)))
 T=add(T,mul(-I('.5'),power(z,6)))
 P=add(mul(m,m,r,r,U),mul(-1,r,r,V,d2),mul(-1,m,m,W,d2),mul(-2,dot(E,E)),
   mul(m,r,d,dd,add(mul(-h,r),mul(h*h,d),mul(2*h-c,T,d))))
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
 X=B('.275','.67')-a;Y=B('2.17655','2.455')-H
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
  assert r<44
  if r%2:
   L,R=split(A,1);p,q,d=y;w=p+q
   sub(L,x,(2*p,w,2*d),r+1);sub(R,x,(w,2*q,2*d),r+1)
  else:
   L,R=split(A,0);p,q,d=x;w=p+q
   sub(L,(2*p,w,2*d),y,r+1);sub(R,(w,2*q,2*d),y,r+1)
 sub(W,(X.l,X.h,1),(Y.l,Y.h,1))
 print(cnt)
certify(sqpoly())
