"""Valley and peak cutoffs for all nine polynomial trials."""
if not __debug__: raise RuntimeError("Python assertions required")
from math import isqrt, comb, lcm
from fractions import Fraction as Q
import numpy as np

if not __debug__:
    raise RuntimeError("Do not run with -O; exact assertions are required")
D=10**18
d,s=Q(".025"),Q("1.336")
f0=[-s*s+2*d*d*Q('2.84')*Q('4.12')-Q('.000025')*Q('3.82')**2,
    2*s-4, 1+16*d-6*d*s-2*d*d*Q('6.96'), -2*d-16*d*d,d*d]
# Exact interval tests for H, H', H'' on the enclosing squared-radius range.
a=[c/(2*i+2) for i,c in enumerate(f0)]
for lim in [5,3,1]:
    for j in range(90,605):
        lo=sum(c*Q(j+(c<0),100)**i for i,c in enumerate(a))
        hi=sum(c*Q(j+(c>0),100)**i for i,c in enumerate(a))
        assert -lim < lo <= hi < lim
    a=[i*c for i,c in enumerate(a) if i]
L=[Q(1)]
for i in range(1,26):
    L.append(L[-1]*i/(2*i+1))
Q0=10**10
# all node bounds absolute error in units 1/Q0
m=np.arange(954,1859,1,dtype=np.int64); M=np.arange(1944,2457,1,dtype=np.int64)
i,j=m[None,:],M[:,None]
y=j*j-i*i
E=np.array([isqrt(int(t)*(Q0//1000)**2) for t in y.ravel()],np.int64).reshape(y.shape)
v=0
for n in range(25,-1,-1):
 v=(v*(j-i))//j + (L[n]*Q0).__floor__()
T0=np.array(E.astype(object)*v*1000//(j*Q0),dtype=np.int64)

cs={(a-b,b):r*comb(a,b)/(2000*(a+1)*(2*b+1)*10**(6*a)) for a,r in enumerate(f0) for b in range(a+1)}
d0=lcm(*(r.denominator for r in cs.values()))
Y=y.astype(object)
Z=i.astype(object)**2
A=i*sum(int(c*d0)*Z**a*Y**b for (a,b),c in cs.items())
I0=np.array((A*E+np.minimum(A,0))//d0,dtype=np.int64)
assert abs(I0).max()<50*Q0
assert T0.min()>0 and T0.max()<12*Q0//10 and E.max()<25*Q0//10

def envelope(r,s,u):
 H=1000*(r+s+u); K=7000*r+8500*s+8000*u; n=1000000-730*r-964*s-906*u
 assert 0<=H<=1600000 and 0<=K<=13000000 and n>=0
 cst=n*10471975512
 Z=H*I0-K*(E+1)+(2*K+n)*T0-cst
 P=np.minimum(np.minimum(Z[:-1,:-1],Z[1:,:-1]),np.minimum(Z[:-1,1:],Z[1:,1:]))
 P-=350*Q0
 def cut(P):
  h=(P+P.min(axis=0)).min(axis=1)
  return -2*(P+h[:,None]).min(axis=0)
 return cut(P),cut(P.T)



U,V=envelope(1350,0,0)
assert U[1794-954:].max()==1118558036638000
assert U[1774-954:].max()<3580000000000000
print(U[1794-954:].max(),U[1774-954:].max())

assert envelope(0,0,310)[0][:990-954].max()==5492609558596080
assert envelope(1350,0,0)[0][1750-954:].max()==5090811618840000
assert envelope(0,0,320)[0][:1030-954].max()==6481300008053760
assert envelope(1350,0,0)[0][1735-954:].max()==6439544022413000
assert envelope(0,0,330)[0][:1090-954].max()==7917917891192080
assert envelope(1350,0,0)[0][1730-954:].max()==6886672245651000
assert envelope(0,0,330)[0][:1110-954].max()==8536090423283960
assert envelope(0,0,340)[0][:1150-954].max()==9307934225165840
assert envelope(1350,0,0)[0][1710-954:].max()==8658634001234000
assert envelope(0,700,0)[1][:1980-1944].max()==9310036914788800
assert envelope(0,0,350)[0][:1180-954].max()==9889183590159400
assert envelope(1350,0,0)[0][1700-954:].max()==9532420150221000
assert envelope(0,700,0)[1][:2000-1944].max()==9837767509632000
# Take the minimum of independently valid upper bounds at each height.
m1=np.full(904,10**18);m2=np.full(512,10**18)
for v in [250,275,300,320,330,340,350,360,370,380,390,400,425,450,475,500,550,
          600,650,700,750,800,850,900,950,1000,1030,1100,1200,1300,1350,1360]:
    for kk in [(v,0,0),(0,v,0),(0,0,v)]:
        if kk[1]>1030 or kk[2]>1100:
            continue
        U,V=envelope(*kk)
        m1=np.minimum(m1,U);m2=np.minimum(m2,V)
for d,a1,b1,c1,expected in [
    (1100,1235,1655,2070,(10929318229432160,10972130778175000,10999488727217200)),
    (1140,1260,1640,2100,(11349096180972160,11342914467375000,11306207286400000))]:
    v=tuple(map(int,(m1[:a1-954].max(),m1[b1-954:].max(),m2[:c1-1944].max())))
    print("D >=",d,"/1000: excluded-region maxima times 10^16:",v,flush=True)
    assert v==expected and max(v)<d*10**13
