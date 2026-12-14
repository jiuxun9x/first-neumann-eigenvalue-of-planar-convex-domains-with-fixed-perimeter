#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <sstream>
#include <chrono>
#include <omp.h>
#if defined(__FAST_MATH__) || defined(NDEBUG) || !defined(_OPENMP)
#error "Require strict floating-point arithmetic, assertions and OpenMP"
#endif
#if FLT_EVAL_METHOD != 0
#error "Need FLT_EVAL_METHOD == 0"
#endif
static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53);
// Each thread checks the floating environment at both ends of every root box.
// Any inexact underflow invalidates a root along with the other exceptions.
// Exact subnormal results need no relative rounding allowance.
constexpr int severe=FE_DIVBYZERO|FE_OVERFLOW|FE_UNDERFLOW|FE_INVALID;
inline void begin_root(){
 if(std::fegetround()!=FE_TONEAREST || std::feclearexcept(FE_ALL_EXCEPT)!=0) std::abort();
 volatile double d=std::numeric_limits<double>::min();
 if(d*0.5==0 || (d*0.5)*2!=d) std::abort();
 if(std::feclearexcept(FE_ALL_EXCEPT)!=0) std::abort();
}
inline void end_root(){if(std::fegetround()!=FE_TONEAREST || std::fetestexcept(severe)!=0)std::abort();}

using namespace std;
constexpr double EPS=2.e-14;

inline double fi(double x){if(!isfinite(x))std::abort();return x;}
// c + sum_i d_i z_i + [-e,e], |z_i|<=1. Coordinates m, M, delta, x.
struct A{
 double c,d[4],e;
 A(double x=0):c(x),d{},e(0){}
 double l()const{return abs(d[0])+abs(d[1])+abs(d[2])+abs(d[3]);}
 double rad()const{return (l()+e)*(1+EPS)+EPS;}
 double mag()const{return (abs(c)+l()+e)*(1+EPS)+EPS;}
 double lo()const{ok();return fi(c-rad()-EPS*mag());}
 double hi()const{ok();return fi(c+rad()+EPS*mag());}
 void ok()const{fi(c);fi(e);for(double v:d)fi(v);if(e<0)abort();}
 double corner(int j)const{
  ok();return fi(c-e+((j&1)?d[0]:-d[0])+((j&2)?d[1]:-d[1])+((j&4)?d[2]:-d[2])+((j&8)?d[3]:-d[3])-EPS*(1+mag()));
 }
};
A iv(double x,double r=5.e-15){A a(x);a.e=r;return a;}
A vx(double x,double r,int i){A a=iv(x);a.d[i]=r;a.e+=EPS;return a;}
A operator+(A a,A b){
 for(int i=0;i<4;i++)a.d[i]+=b.d[i];
 a.c+=b.c;a.e+=b.e; a.e+=EPS*(1+abs(a.c)+a.l()+a.e);return a;
}
A operator-(A a){a.c=-a.c;for(double& u:a.d)u=-u;return a;}
A operator-(A a,A b){return a+(-b);}
A operator*(A a,A b){
 A z(a.c*b.c);
 for(int i=0;i<4;i++)z.d[i]=a.c*b.d[i]+a.d[i]*b.c;
 z.e=abs(a.c)*b.e+abs(b.c)*a.e+(a.l()+a.e)*(b.l()+b.e)+EPS*(1+(abs(a.c)+a.l()+a.e)*(abs(b.c)+b.l()+b.e));
 return z;
}
A operator*(A a,double s){
 a.c*=s;for(double&v:a.d)v*=s;
 a.e=a.e*abs(s);a.e+=EPS*(1+abs(a.c)+a.l()+a.e);return a;
}
A operator*(double s,A a){return a*s;}
A inv(A a){
 if(a.lo()<=0)throw 1;
 A b(1/a.c);double u=b.c*b.c;
 for(int i=0;i<4;i++)b.d[i]=-u*a.d[i];
 b.e=u*(a.e+a.rad()*a.rad()/a.lo());
 b.e+=EPS*(1+b.mag());return b;
}
A operator/(A a,A b){return a*inv(b);}
A operator/(A a,double b){return a*iv(1/b,EPS*abs(1/b));}
A sq(A x){return x*x;}
A root(A a){
 if(a.lo()<=0)throw 1;
 A b(sqrt(a.c));double u=.5/b.c;
 for(int i=0;i<4;i++)b.d[i]=u*a.d[i];
 b.e=u*a.e+.125*a.rad()*a.rad()/(a.lo()*sqrt(a.lo()));
 b.e+=EPS*(1+b.mag());return b;
}
// small argument Taylor at center. Certified remainder for |x|<.72 and <1.5 resp.
A atanA(A a){
 assert(abs(a.c)<.72);
 double x=a.c,h=0;
 for(int i=60;i>=0;i--)h=1./(2*i+1)-x*x*h;
 A b(double(h*x));double u=1/(1+a.c*a.c);
 for(int i=0;i<4;i++)b.d[i]=u*a.d[i];
 b.e=3e-13*(1+a.rad())+u*a.e+.33*a.rad()*a.rad();
 b.e+=EPS*(1+b.mag());return b;
}
A trig(A a,bool sine){
 assert(abs(a.c)<1.5);
 double x=a.c,h=1;
 for(int j=12;j>0;j--)h=1-x*x*h/((2*j+sine)*(2*j-1+sine));
 A b(double(h*(sine?x:1)));h=1;
 for(int j=12;j>0;j--)h=1-x*x*h/((2*j+!sine)*(2*j-1+!sine));
 double u=double(h*(sine?1:-x));
 for(int i=0;i<4;i++)b.d[i]=u*a.d[i];
 b.e=3e-13*(1+a.rad())+abs(u)*a.e+.5*a.rad()*a.rad();
 b.e+=EPS*(1+b.mag());return b;
}
struct C{
 A x,y; C(A X=A(),A Y=A()):x(X),y(Y){}
};
C operator+(C a,C b){return {a.x+b.x,a.y+b.y};}
C operator-(C a,C b){return {a.x-b.x,a.y-b.y};}
C operator*(C a,A b){return {a.x*b,a.y*b};}
C operator*(C a,double b){return {a.x*b,a.y*b};}
C operator*(C a,C b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
C operator*(A b,C a){return a*b;}
C J(C a){return {-a.y,a.x};}
A dot(C a,C b){return a.x*b.x+a.y*b.y;}
A n2(C x){return dot(x,x);}

struct FH{C F,U,V;};
const int bin[11][11]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1},{1,7,21,35,35,21,7,1},{1,8,28,56,70,56,28,8,1},{1,9,36,84,126,126,84,36,9,1},{1,10,45,120,210,252,210,120,45,10,1}};
const double gy[4]={.06943184420297371,.33000947820757187,.6699905217924281,.9305681557970263};
const double gw[4]={.17392742256872693,.32607257743127307,.32607257743127307,.17392742256872693};
