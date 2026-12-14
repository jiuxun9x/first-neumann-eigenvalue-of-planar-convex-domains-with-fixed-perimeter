#include "affine.hpp"
// Set once, before starting the OpenMP workers.
int sl, profile; double prices[43];
struct Arm{
 A m,M,l,t,T,d,w,s,c,g,k,aa,xx[27],cc[5],ia,ib,jx,jy;
 C a,b,a2,b2,a3,b3,f,h,j,o,P,C0;
 A L0,A0,base,eps,G,lowU;
 Arm(A m0,A M0,A d0,const double*Y):
 m(m0),M(M0),d(d0){
  k=iv(Y[0]);aa=iv(Y[1]);for(int i=0;i<27;i++)xx[i]=iv(Y[2+i]);
  for(int i=0;i<5;i++){cc[i]=iv(Y[29+i]);if(Y[29+i]==0)cc[i]=0;if(Y[29+i]<0||(cc[i]*m-k).hi()>0)throw 1;}
  l=root(sq(M)-sq(m));T=l/(M+m);t=2*atanA(T);
  A sd=trig(d,true),cd=trig(d,false);
  w=sd/(1+cd);
  P={m*cd-l*sd,l*cd+m*sd};o=P*inv(M);
  s=o.y;c=o.x;g=xx[0];
  ia=inv(m);ib=inv(P.y);jx=-c*inv(s)*ia;jy=ib;
  A dm=m-iv(1.4),dM=M-iv(2.2);
  a=C(xx[1]+dm*xx[5],xx[17]); b=o*C(xx[9]+dM*xx[13],xx[18]);
  a2=C(xx[2]+dm*xx[6]); b2=o*(xx[10]+dM*xx[14]);
  a3=C(xx[3]+dm*xx[7]); b3=o*(xx[11]+dM*xx[15]);
  f={xx[21],xx[22]};h={xx[23],xx[24]};j={xx[25],xx[26]};
  A E0=1-w*(c/s),E1=m*w*ib,u=m*w;
  L0=l+2*u;A0=m*L0*.5;
  C z=C(-xx[19],xx[4]+dm*xx[8])+o*C(xx[20],-(xx[12]+dM*xx[16]));
  A S0;
  for(int u1=0;u1<4;u1++)for(int u2=0;u2<4;u2++){
   A x=iv(gy[u1]),v=iv(gy[u2]),w0=iv(gw[u1])*iv(gw[u2])*x;
   for(int i=0;i<2;i++){
    A X=x*(i?(E0*v):(1-v+E0*v));
    A Y=x*(i?(1-v+E1*v):(E1*v));
    A W=w0*m*(i?l+u:u);
    FH p=eval(X,Y);
    C r=C(m*X)+P*Y;
    S0=S0+W*(n2(p.F)-n2(p.U)-n2(p.V));z=z+(p.F-r*g)*W;
   }
  }
  C0=z*inv(A0);
  A pi=iv(3.14159265358979323846);
  base=S0-n2(z)*inv(A0)-k*(L0-2*pi/3)-aa*(d+t-pi/3);
  
  for(int r:{sl,(sl+1)%6}){
    A z=(r%2?M-iv(2.3):m-iv(1.45));
    base=base+(sl%2?-1:1)*z*(iv(prices[31+r])+z*iv(prices[37+r]));
  }
  A Afix=m*(l+m*d)*.5;
  eps=10*m*m*(w-d*.5)/Afix;
  G=iv(.9)*Afix/t;
 }
 FH eval(A x,A y)const{
  C z0=a2+a3*x,z1=b2+b3*y,z2=f+j*x+h*y;
  C u=a+x*(z0*2+a3*x)+y*(z2+j*x);
  C v=b+y*(z1*2+b3*y)+x*(z2+h*y);
  return {(a+z0*x)*x+(b+z1*y)*y+z2*(x*y),u*ia,u*jx+v*jy};
 }
 FH phys(C x)const{return eval(x.x*ia+x.y*jx,x.y*ib);}

 A lowfee(int N,int L)const{
  A total=0;
  for(int i=0;i<N;i++){
   A q=vx((i+.5)/N,.5/N,3),ang=q*d;
   A h=m*(inv(trig((i*2<N?q:1-q)*d,false))-1);
   C dir(trig(ang,false),trig(ang,true));
   for(int j=0;j<L;j++){
    A rr=m+iv((j+.5)/L,.5/L+EPS)*h;C X=dir*rr;
    FH p=phys(X);C zz=p.F-X*g;
    A f=n2(p.F)-n2(p.U)-n2(p.V)-2*dot(C0,zz)+n2(C0)+eps*n2(zz-C0)-2*k*ia;
    if(f.hi()>0)total=total+max(0.,(f*h*rr).hi());
   }
  }
  return total*d/(N*L);
 }
 double low(int N)const{
  double u=-1.e10;
  for(int i=0;i<N;i++){
   A q=vx((i+.5)/N,.5/N,3),ang=q*d;
   A rr= m*(1+iv(.5,.50000000000001)*(inv(trig((i*2<N?q:1-q)*d,false))-1));
   C X(trig(ang,false)*rr,trig(ang,true)*rr);
   FH p=phys(X);C zz=p.F-X*g;
   A f=n2(p.F)-n2(p.U)-n2(p.V)-2*dot(C0,zz)+n2(C0)+eps*n2(zz-C0)-2*k*ia;
   u=max(u,f.hi());
  }
  return u;
 }
};

inline A mix4(const A*c,A x,int n){
 A a[5];for(int i=0;i<=n;i++)a[i]=c[i];
 for(int j=n;j>0;j--)for(int i=0;i<j;i++)a[i]=a[i]*(1-x)+x*a[i+1];
 return a[0];
}
void radbox(const Arm&k,double x0,double rx,double*result,int div){
 A x=vx(x0,rx,3),u=x*k.T,h=inv(1+sq(u)),cb=(1-sq(u))*h,sb=2*u*h;
 A jac=2*k.T*h,co=k.c*cb+k.s*sb,si=k.s*cb-k.c*sb;
 A R1=2*k.M*sb;
 double R=R1.hi();
 if(si.lo()>0)R=min(R,((k.m-k.P.x)/si).hi());
 if(R<0||!isfinite(R))throw 1;
 A b0=(k.T-u)/(1+k.T*u),d0=inv(k.m+k.M*cb);
 A d1=(b0+k.w)/(k.l+k.m*k.w);
 if(d1.c<d0.c)d0=d1;
 if(k.w.hi()>0 && 1-k.w.hi()*b0.hi()>.01){
  double w2=k.w.hi(),b1=b0.hi(),b2=max(0.,b0.lo());
  double s2=(k.l.hi()+k.m.hi()*w2)*(1+b1*b1)/(1-b1*w2)*(w2/(b2+w2));
  R=min(R,s2*(1+1.e-12)+1.e-12);
 }
 A g=mix4(k.cc,x,4),dd[4];
 for(int j=0;j<4;j++)dd[j]=4*(k.cc[j+1]-k.cc[j]);
 A gp=mix4(dd,x,3)*inv(jac);
 A p1=((k.M*cb-k.m)*gp-(k.k-k.m*g)*b0)*R;
 A p2=(-(g+(k.k-k.m*g)*d0)*R)*R;
 A wm=k.m+k.M*cb,la=wm*d0-1;
 if (la.hi()>20. || R>20.) throw 1;
 // Quadratic improvement to the secant, applied on true rays first.
 A cor=(k.k-k.m*g)*R*R/(2*wm*(k.l+iv(max(0.,la.hi())*R,1e-13)));
 p2=p2+2*(k.M*sb+la*k.l)*cor;
 A p3=-(1-sq(la))*R*cor;
 C D(si*R,-co*R);
 FH a=k.eval(0,1),b=k.phys(k.P+D),c=k.phys(k.P+D*.5);
 C F[4]={a.F,a.F+(a.U*D.x+a.V*D.y)*(A(1)/3),b.F-(b.U*D.x+b.V*D.y)*(A(1)/3),b.F};
 C um=c.U*2-(a.U+b.U)*.5, vm=c.V*2-(a.V+b.V)*.5;
 C U[4]={a.U,(a.U+um*2)*(A(1)/3),(b.U+um*2)*(A(1)/3),b.U};
 C V[4]={a.V,(a.V+vm*2)*(A(1)/3),(b.V+vm*2)*(A(1)/3),b.V};
 C W[4],X[4];
 A Z[7];
 for(int i=0;i<4;i++){
  X[i]=k.P+D*(A(i)/3);
  F[i]=F[i]-k.C0;
  W[i]=F[i]-X[i]*k.g;
  for(int j=0;j<=i;j++){
   A d=dot(F[i],F[j])-dot(U[i],U[j])-dot(V[i],V[j])+k.g*dot(k.C0,X[i]+X[j]);
   Z[i+j]=Z[i+j]+d*(bin[3][i]*bin[3][j]*(i==j?1:2));
  }
 }
 for(int i=0;i<=6;i++)Z[i]=Z[i]/bin[6][i];
 A Y[9];C X1[6];
 for(int i=1;i<=7;i++)Y[i+1]=Y[i]+Z[i-1]*i/56;
 for(int i=1;i<=4;i++)X1[i+1]=X1[i]+W[i-1]*(A(i)/20);
 for(int i=0;i<9;i++)Y[i]=Y[i]*R*R+p1*i/8+p2*(i*(i-1))/56+p3*(i*(i-1)*(i-2))/336;
 A N[11],H[11],H2[3]={k.G,k.G,k.G+A(R)*R*.5};
 for(int i=0;i<=8;i++)for(int j=0;j<=2;j++)N[i+j]=N[i+j]+Y[i]*H2[j]*(bin[8][i]*bin[2][j]);
 for(int i=2;i<=5;i++)for(int j=2;j<=i;j++)N[i+j]=N[i+j]-dot(X1[i],X1[j])*R*R*R*R*(bin[5][i]*bin[5][j]*(i==j?1:2));
 for(int i=0;i<=10;i++){
  N[i]=N[i]*jac/bin[10][i];
  H[i]=k.G+A(R)*R*(i*(i-1))/180;
 }
 double best[16]={};
 auto cut=[&](auto&& self,const A*n,const A*h,int depth)->void{
  if(depth>0){
   A nn[11],hh[11],nl[11],nr[11],hl[11],hr[11];
   for(int i=0;i<11;i++)nn[i]=n[i],hh[i]=h[i];
   for(int j=10;j>=0;j--){
    nl[10-j]=nn[0];nr[j]=nn[j];hl[10-j]=hh[0];hr[j]=hh[j];
    for(int i=0;i<j;i++)nn[i]=(nn[i]+nn[i+1])*.5,hh[i]=(hh[i]+hh[i+1])*.5;
   }
   self(self,nl,hl,depth-1);self(self,nr,hr,depth-1);
  }else for(int i=0;i<=10;i++){
   if(n[i].lo()>0)continue;
   A p=n[i]/h[i];
   for(int j=0;j<16;j++)best[j]=min(best[j],p.corner(j));
  }
 };
 cut(cut,N,H,div);
 for(int j=0;j<8;j++)result[j]+=(best[j]+best[j+8])*.5;
}
double check(double m,double M,double d,double em,double eM,double ed,const double*Y,int N,int div=1){
 try{
  for(int j=0;j<34;j++)if(abs(fi(Y[j]))>40.)abort();
  Arm k(vx(m,em,0),vx(M,eM,1),vx(d,ed,2),Y);
  double du=k.low(12);
  
  A penalty=sq(k.m)*(k.w-k.d*.5)*max(du,0.); if(du>0)penalty=k.lowfee(N<=48?24:32,N<=48?4:6);
  double R[8]={};double best=1.e10;
  for(int i=0;i<N;i++){
    double x0=1.-double((i+1)*(i+1))/(N*N),x1=1.-double(i*i)/(N*N);
    double RR[8]={};radbox(k,(x0+x1)*.5,(x1-x0)*.5,RR,div);
    for(int j=0;j<8;j++)R[j]+=RR[j]*(2*i+1)/N;
  }
  for(int i=0;i<8;i++)best=min(best,(k.base-penalty).corner(i)+R[i]/N);
  if(!isfinite(best)||N>4096)throw 1;
  return best-1.e-8*(1+abs(best)+k.base.mag());
 }catch(int){return -1.e9;}
}

// Floating proposal only: no result below is accepted without check().
using Z=complex<double>;
struct H4{
 Z v[16]={};
 Z &a(int i,int j){return v[4*i+j];}
 void operator+=(const H4&A){for(int i=0;i<16;i++)v[i]+=A.v[i];}
 double cost(const Z*x)const{
  Z ans=0.;for(int i=0;i<4;i++)for(int j=0;j<=i;j++)ans+=(i==j?1.:2.)*conj(x[i])*x[j]*v[4*i+j];
  return ans.real();
 }
 void solve(Z*x)const{
  Z H[4][4]={}; for(int i=1;i<4;i++)for(int j=0;j<=i;j++)H[i][j]=v[4*i+j],H[j][i]=conj(H[i][j]);
  for(int p=1;p<4;p++){
    double t=H[p][p].real();
    for(int j=0;j<4;j++)H[p][j]/=t;
    for(int i=1;i<4;i++)if(i!=p){
     Z q=H[i][p];for(int j=0;j<4;j++)H[i][j]-=q*H[p][j];
    }
  }
  x[0]=1.;for(int i=1;i<=3;i++)x[i]=-H[i][0];
 }
};
H4 blend(const H4&A,const H4&B,double k){H4 D;for(int j=0;j<16;j++)D.v[j]=(1.-k)*A.v[j]+k*B.v[j];return D;}
double evalg(double u,int n,const double*Y){
 double h[5];for(int j=0;j<=n;j++)h[j]=Y[j];
 while(n>0){for(int j=0;j<n;j++)h[j]+=u*(h[j+1]-h[j]);n--;}
 return h[0];
}
void robust(double m,double M,double d,double*Y,int N=12,int Q=10,int it=5){
 double l=sqrt(M*M-m*m),u=m*tan(d/2),t=acos(m/M),T=l/(M+m),D=t+d,c=cos(D),s=sin(D),area=m*(l+2*u)*.5;
 Z I(0,1),o(c,s),P=M*o,E(m,u);
 double*xx=Y+2,dm=m-1.4,dM=M-2.2;
 Z a(xx[1]+dm*xx[5],xx[17]),b=o*Z(xx[9]+dM*xx[13],xx[18]);
 Z a2=xx[2]+dm*xx[6],b2=o*(xx[10]+dM*xx[14]);
 Z a3=xx[3]+dm*xx[7],b3=o*(xx[11]+dM*xx[15]);
 Z z[4]={Z(-xx[19],xx[4]+dm*xx[8])+o*Z(xx[20],-(xx[12]+dM*xx[16]))};
 Z C0[4]={};
 H4 base;
 auto add=[&](Z point,double w,H4&A,Z*Z0,bool offset){
  double X=(point.real()-c*point.imag()/s)/m,W=point.imag()/(M*s);
  Z f[4]={(a+(a2+a3*X)*X)*X+(b+(b2+b3*W)*W)*W,X*W,X*W*W,X*X*W};
  Z U[4]={a+(2.*a2+3.*a3*X)*X,W,W*W,2*X*W};
  Z V[4]={b+(2.*b2+3.*b3*W)*W,X,2*X*W,X*X};
  Z0[0]-=w*xx[0]*point;
  for(int p=0;p<4;p++)f[p]-=C0[p],U[p]/=m,V[p]=(V[p]/M-U[p]*c)/s,Z0[p]+=w*f[p];
  for(int p=0;p<4;p++)for(int q=0;q<=p;q++)
    A.a(p,q)+=w*(conj(f[p])*f[q]-conj(U[p])*U[q]-conj(V[p])*V[q]);
  if(offset){
   A.a(0,0)+=2*w*xx[0]*real(conj(C0[0])*point);
   for(int p=1;p<4;p++)A.a(p,0)+=w*xx[0]*conj(C0[p])*point;
  }
 };
 for(int k=0;k<2;k++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){
   double x=gy[i],v=gy[j],w=gw[i]*gw[j]*x*m*(k?l+u:u);
   add(x*((1-v)*(k?P:Z(m))+v*E),w,base,z,false);
 }
 for(int p=0;p<4;p++)for(int q=0;q<=p;q++)base.a(p,q)-=conj(z[p])*z[q]/area;
 for(int p=0;p<4;p++)C0[p]=z[p]/area;
 H4 G[36][32];double piw=.9*m*(l+m*d)*.5/t;
 double dg[4];for(int i=0;i<4;i++)dg[i]=4*(Y[30+i]-Y[29+i]);
 for(int i=0;i<N;i++){
   double B=t*(i+.5)/N,h=M*cos(B),b0=tan((t-B)*.5),u0=tan(B*.5),x=u0/T;
   double g=evalg(x,4,Y+29),gp=evalg(x,3,dg)*(1+u0*u0)/(2*T);
   double g1=(h-m)*gp-(Y[0]-m*g)*b0,g2=-g-(Y[0]-m*g)*min(1./(h+m),(b0+u/m)/(l+u));
   double R=min(2*M*sin(B),(m-M*c)/sin(D-B));
   double la=(h+m)*min(1./(h+m),(b0+u/m)/(l+u))-1;
   double gain=(Y[0]-m*g)/(2*(h+m)*(l+R*max(0.,la)));
   g2+=gain*2*(M*sin(B)+la*l);
   double g3=-gain*(1-la*la);
   Z v(sin(D-B),-cos(D-B));
   for(int j=1;j<=Q;j++){
    double r=R*j/Q,w=t/N;H4&B=G[i][j];Z Z0[4]={};
    for(int j0=0;j0<4;j0++)add(P+r*gy[j0]*v,r*r*gy[j0]*gw[j0],B,Z0,true);
    B.a(0,0)+=r*(g1+r*(g2+r*g3));
    for(int p=0;p<4;p++)for(int q=0;q<=p;q++)B.a(p,q)=w*(B.a(p,q)-conj(Z0[p])*Z0[q]/(piw+r*r*.5));
   }
 }
 H4 A=base;Z bestx[4]={},x[4];double best=-1.e9;
 for(int k=0;k<it;k++){
   A.solve(x);H4 B=base;
   for(int i=0;i<N;i++){
    double low=0.;int j0=0;
    for(int j=1;j<=Q;j++){double p=G[i][j].cost(x);if(p<low)low=p,j0=j;}
    B+=G[i][j0];
   }
   double val=B.cost(x);if(val>best){best=val;copy(x,x+4,bestx);}
   if(val>A.cost(x)-.0001)break;
   double left=0.,right=1.;
   for(int j=0;j<13;j++){
     double p=(left+right)*.5;
     blend(A,B,p).solve(x);
     if(B.cost(x)>A.cost(x))right=p;else left=p;
   }
   A=blend(A,B,left);
 }
 for(int j=1;j<=3;j++)Y[21+2*j]=round(bestx[j].real()*1.e5)/1.e5,Y[22+2*j]=round(bestx[j].imag()*1.e5)/1.e5;
}
double coef[23];
// Same rounded cost parameters and local search settings as the numerical proposal.
// Local fits affect neither the ray traces nor the linear constraints.
// Every proposed coefficient passes through the enclosure calculation.
void param(double m,double M,double d,double*Y){
 for(int i=0;i<23;i++)Y[i]=coef[i];
 using Controls=array<double,5>;
 Controls g={0,.13,.16,.26,.11};
 if(profile==3 && d>.67){
   if(M<2.055)g={0,0,.028,.05,.025};
   else if(M<2.245)g={0,.02,.095,.09,.05};
   else g={0,.045,.14,.10,.058};
 }
 if(profile>=4 && profile<=5 && !sl){
   if(m<1.55)g={0,.025,.115,.088,.04};
   else if(m>1.63)g={0,.08,.08,.15,.12};
   else g={0,.045,.105,.115,.08};
 }
 if(profile==6 && !sl){
   if(m<1.46)g={0,0,.08,.04,0};
   else if(m<1.51)g={0,.025,.052,.055,.015};
   else if(m<1.56)g={0,.03,.055,.083,.035};
   else if(m<1.61)g={0,.05,.05,.108,.065};
   else if(m<1.65)g={0,.055,.041,.142,.105};
   else g={0,.096,.045,.153,.104};
 }
 if(profile>=7 && !sl){
   const double v=clamp(5*(m-1.31),0.,1.);
   g={0,.035*v,.055*v,.075*v,.036*v};
 }
 for(int i=0;i<5;i++)Y[29+i]=round(g[i]*Y[0]*1.e4)/1.e4;
 robust(m,M,d,Y,d>.9?25:16,12,d>.9?11:7);
}
double threshold;

constexpr int depth=1;
struct Report{long long count=0,fail=0,inv=0;double low=1.e9,fw=1.e9,tm=0,tM=0,td=0;};
void rec(Report&r,int a,int b,int c,int ea,int eb,int ec){
 const double den=1.e6;
 double m=a/den,M=b/den,d=c/den,ra=ea/den,rM=eb/den,rd=ec/den;
 double Y[34];param(m,M,d,Y);
 int n=ea>=9000?32:48;
 double h=check(m,M,d,ra,rM,rd,Y,n,depth);
 r.inv++;
 if(h<threshold&&ea<=2500){h=check(m,M,d,ra,rM,rd,Y,80,depth+1);r.inv++;}
 if(h>threshold){r.count++;r.low=min(r.low,h);return;}
 if(ea<=1250){
  if(sl && d<.015){
   for(int z0:{4,8}){
    double lb=1e9;
    for(int j=0;j<z0;j++){
     double dc=d+rd*((2*j+1.)/z0-1.);
     lb=min(lb,check(m,M,dc,ra,rM,rd/z0,Y,z0==4?72:120,2)); r.inv++;
     if(lb<=threshold)break;
    }
    if(lb>threshold){ r.count++;r.low=min(r.low,lb);return;}
   }
  }
  h=check(m,M,d,ra,rM,rd,Y,160,depth+2);r.inv++;
  if(h>threshold){r.count++;r.low=min(r.low,h);return;}
  if(ea<=625){r.fail++;
  if(h<r.fw)r.fw=h,r.tm=m,r.tM=M,r.td=d;
  return;
  }
 }
 assert(ea%2==0&&eb%2==0&&ec%2==0);
 for(int i:{-1,1})for(int j:{-1,1})for(int k:{-1,1})rec(r,a+i*ea/2,b+j*eb/2,c+k*ec/2,ea/2,eb/2,ec/2);
}


#include "templates.hpp"
// Coordinates are thousandths, thresholds are in units of 1/10000.
int main(int argc,char**argv){
 if(argc!=10)return 2;
 profile=stoi(argv[1]);sl=stoi(argv[2]);
 if(profile<0 || profile>8 || sl<0 || sl>5) return 2;
 for(int i=0;i<43;i++) prices[i]=templates[profile][i]/1.e6;
 for(int i=0;i<19;i++)coef[i]=prices[i];
 const int L=(sl+sl%2)%6,H=sl+1-sl%2,sign=1-2*(sl%2);
 coef[19]=sign*prices[19+L];coef[20]=sign*prices[19+H];
 coef[21]=sign*prices[25+L];coef[22]=sign*prices[25+H];
 threshold=stoi(argv[3])/1.e4;
 const int m0=stoi(argv[4]),m1=stoi(argv[5]),M0=stoi(argv[6]),M1=stoi(argv[7]),
           d0=stoi(argv[8]),d1=stoi(argv[9]);
 if(!(950<=m0&&m0<m1&&m1<=1860&&1940<=M0&&M0<M1&&M1<=2456 && M1-M0>=20&&
      0<=d0&&d0+20<=d1&&d1<=1200&&abs(threshold)<1))return 2;
 const int nm=(m1-m0+19)/20,nM=(M1-M0+19)/20,nd=(d1-d0+19)/20;
 Report all;
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<nm*nM*nd;j++){
  const int a=(m0+20*(j%nm)+10)*1000,b=(min(M1-20,M0+20*(j/nm%nM))+10)*1000,c=(min(d1-20,d0+20*(j/(nm*nM)))+10)*1000;
  begin_root();
  Report sub;rec(sub,a,b,c,10000,10000,10000);
  end_root();
  #pragma omp critical
  {
    all.inv+=sub.inv;all.count+=sub.count;all.fail+=sub.fail;all.low=min(all.low,sub.low);
    if(sub.fw<all.fw)all.fw=sub.fw,all.tm=sub.tm,all.tM=sub.tM,all.td=sub.td;
  }
 }
 cout<<"roots "<<nm*nM*nd<<" leaves "<<all.count<<" calls "<<all.inv
     <<" score "<<setprecision(14)<<all.low<<" failed "<<all.fail;
 if(all.fail)cout<<" worst "<<all.fw<<" at "<<all.tm<<" "<<all.tM<<" "<<all.td;
 cout<<endl;
 if(all.fail!=0 || !(all.low>threshold) || !isfinite(all.low) ||
    all.count<nm*nM*nd || all.inv<all.count)return 1;
}
