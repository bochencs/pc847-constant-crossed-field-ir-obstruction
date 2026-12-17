"""Seeded Sobol proper-time quadrature cross-check at chi = 1 across r = 10^{-1}..10^{-4} for PC-847."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import qmc
from scipy.integrate import quad
import moments
rho=np.exp(-1j*np.pi/6)
c0=1/(4*np.pi)
rs=np.array([.1,.01,.001,.0001])
E=lambda t:np.exp(1j*t)
def single(s,v,f):
 h=s+v;x=s/h;q=1-x
 return -x*s*(1+(f*q*s)**2/3),h,4*(1+x+2*q*(3-2*x)*(f*s)**2/3)
def kernel(pair):
 phase,h,N=pair
 return E(phase)*N/h**2
def selfenergy(r):
 # integrate in s and v on logarithmic scales by product Gauss
 t,y=np.polynomial.legendre.leggauss(52)
 t=(np.arange(-40,30,2)[:,None]+1+t).flatten()
 w=np.tile(y,len(t)//len(y))
 s=rho*np.exp(t)[:,None];v=rho*np.exp(t)
 val=(kernel(single(s,v,1))-kernel(single(s,v,0)))*s*v*w*w[:,None]*E(-v*r*r)
 return c0*val.sum()
def extra(r):
 def z(x):
  l=x*x+(1-x)*r*r
  return 2*(1-x)*np.log(l)+4*x*(1-x*x)/l
 return c0*(quad(z,0,1,points=[r],epsabs=1e-12,epsrel=1e-12)[0]-2)
def moment(fn,a,b,c,v,w,f):
 H,U,N=fn(a,b,c,v,w,f)
 return E(H)*N/U**2
def remap(x):
 # Concentrate sample points near both zero virtual time and large virtual time.
 return x*x/(x*x+(1-x)**2), 2*x*(1-x)/(x*x+(1-x)**2)**2
def pairmap(t,p):
 # Invert a 50/50 mixture covering both vacuum and field photon-time scales
 a=t*(1+t);b=a+t**4
 j=(a+b)*(1-2*p)
 root=(j*j+16*p*(1-p)*a*b)**0.5
 if isinstance(p,np.ndarray):
  val=np.where(p>.5,(root-j)/(4*(1-p)),4*p*a*b/np.where(p>.5,1,root+j))
 else:
  val=(root-j)/(4*(1-p)) if p>.5 else 4*p*a*b/(root+j)
 return val,2/(a/(a+val)**2+b/(b+val)**2)

def rainbow(pts,f):
 z,y,u,j,p=pts
 y,dy=remap(y)
 j,dj=remap(j)
 p,dp=remap(p)
 # outer split, time and ratio. Truncate far in the damped tail at r >= 1e-4
 L= np.log1p(500000)
 d=np.expm1(z*L); b=u/(1-u)
 v,dv=pairmap(d,y)
 w,dw=pairmap(b,j)
 jac=dy*dj*dp*L*(1+d)*d*dv*dw/(1-u)**2*rho**5
 a=rho*d*p;b=b*rho;c=rho*d*(1-p);v=v*rho;w=w*rho
 h=w+b;x=b/h
 A=moment(moments.A,a,b,c,v,w,f)
 Z=moment(moments.Z,a,b,c,v,w,f)
 R=moment(moments.R,a,b,c,v,w,f)
 m=A*E(-x*b)*(2+2*x)/h**2
 k=Z*E(-h)*2*(1-x)/h**2
 return np.array([(-1j*c0**2)*jac*(R*E(-r*r*(v+w))-m*E(-r*r*(v+w))+k*E(-r*r*v)) for r in rs])
def crossed(pts,f):
 z,y,u,j,p=pts
 y,dy=remap(y)
 j,dj=remap(j)
 p,dp=remap(p)
 d=z/(1-z);e=u/(1-u);b=np.minimum(d,e)*p
 v,dv=pairmap(d,y);w,dw=pairmap(e,j)
 jac=dy*dj*dp*np.minimum(d,e)*dv*dw/(1-u)**2/(1-z)**2*rho**5
 a=rho*(d-b);c=rho*(e-b);b=rho*b;v=rho*v;w=rho*w
 X=moment(moments.X,a,b,c,v,w,f)
 h1=a+b+v;h2=b+c+w
 sub1=-2j*E(-h1)*kernel(single(c,w,f))/h1**3
 sub2=-2j*E(-h2)*kernel(single(a,v,f))/h2**3
 return np.array([(-1j*c0**2)*jac*(X*E(-r*r*(v+w))+sub1*E(-r*r*w)+sub2*E(-r*r*v)) for r in rs])
def bubble(pts,f):
 z,y,t,u,_=pts
 y,dy=remap(y)
 s=z/(1-z);v,dv=pairmap(s,y);h=t/(1-t)
 jac=dy*dv/(1-z)**2/(1-t)**2*rho**3
 s=s*rho;v=v*rho;h=h*rho
 B=u*(1-u)
 H,G,N=single(s,v+B*h,f)
 x=s/G;q=1-x
 Delta=h**3*B**2*f**2*x/(3*G)
 phase=E(H-Delta*x*G)
 gpart=2*B*(phase*(N+4*Delta)/G**2-kernel(single(s,v,f)))
 l=-s*f*q*x
 k=-s*s*f*f*x*q*(2-3*x)/3-Delta
 # The Fourier derivative also hits -2*(n.k)**2 in both rank-one traces.
 t2=2*f*l*s*x**3-2j/G-2j*x/G+2*k*x*x-2*x**3
 t1=t2+8*f*l*s*x*q+4*l*l
 pol=2*f*f*h*h*B*phase/(3*G**2)*((1-B)*t1+(1+2*B)*t2)
 return np.array([jac*c0/np.pi*E(-h-v*r*r)/h*(1j*v*pol-(1-1j*r*r*v)*gpart) for r in rs])
def run(m,n):
 f1=np.array([selfenergy(r) for r in rs]);extra_term=f1*np.array([extra(r) for r in rs])
 print("f1",f1,"extra",extra_term,flush=True)
 records=[]
 for i in range(n):
  engine=qmc.Sobol(5,scramble=True,seed=847+i)
  total=np.zeros((3,len(rs)),complex)
  for j in range(2**max(0,m-12)):
   pts=engine.random(2**min(12,m)).T
   for k,func in enumerate([rainbow,crossed,bubble]):
    far=func(pts,1)-func(pts,0)
    total[k]+=far.sum(axis=1)/2**m
  records.append(total)
  print(i,total.sum(axis=0)+extra_term,flush=True)
 mean=np.mean(records,axis=0);dev=np.std(records,axis=0)/np.sqrt(n)
 print('R X B',mean,'spread',dev,'combined',mean.sum(axis=0)+extra_term)
 print('increment',(np.diff(mean.sum(axis=0)+extra_term)/np.log(10)), 'expected',-2/np.pi*f1[-1])
 os.makedirs('diagnostics',exist_ok=True)
 np.savez('diagnostics/common%d.npz'%m,raw=records,extra=extra_term,f1=f1)
if __name__=='__main__':
 args=list(map(int,sys.argv[1:])) if sys.argv[1:] else [14,4]
 run(*args)
