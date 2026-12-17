#!/usr/bin/env python3
"""Exact symbolic Clifford-algebra, proper-time characteristic, polarization-tensor, and Lean 4.35.0 verifier for PC-847.

Verifies the one-interval characteristic and spin factors (8), free rank-one Gaussian moments
(20) and (22), Clifford traces, polarization identity (18)-(19), UV/soft rational-function limits,
and compiles PC847.lean under Lean 4.35.0 (standard axioms only).
"""
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
import integral
import verify_soft_rainbow_convergence as soft
import sympy as sy
from sympy.physics.matrices import mgamma
from fractions import Fraction
from sympy.polys.fields import field
from sympy.polys.domains import QQ_I
import subprocess
if not __debug__:
    raise RuntimeError("Use assertions (remove -O).")
g=[mgamma(i) for i in range(4)]
p=g[0]; n=p-g[3]; a=-g[1]; N=n*a; I=sy.eye(4)
eta=sy.diag(1,-1,-1,-1)
for i in range(4):
    for j in range(4):
        assert g[i]*g[j]+g[j]*g[i]==2*eta[i,j]*I
assert N*N==sy.zeros(4) and n*N==N*n==sy.zeros(4)
assert (I+p)*n*(I+p)==2*(I+p)
assert sum([eta[i,i]*(I+p)*g[i]*(I+p)*g[i]*(I+p) for i in range(4)],sy.zeros(4))==4*(I+p)
x,s,chi=sy.symbols('x s chi')
q=1-x
U=I-chi*s*N;V=I+chi*s*q*N
ng=sy.Matrix([1,0,0,1]); ag=sy.Matrix([0,1,0,0])

def test_one_interval_characteristic():
    # Projections of L(-t)k with nk=x and independent pk, ka.
    t,u,pk,ka=sy.symbols('t u pk ka')
    pk_t=pk-2*t*ka+2*t**2*chi**2*x
    ak_t=ka-2*t*chi**2*x
    pH,aH,nH=[sy.integrate(z,(t,0,s)) for z in (pk_t,ak_t,x)]
    pair=x*ak_t.subs(t,u)-ak_t*x  # k(t).f k(u)
    ordered=sy.integrate(pair,(t,0,u),(u,0,s))
    # Compare phases divided by i, with the common free Gaussian removed.
    def phase(ph,ah,nh,comm):
        return -2*ph-2*ah*nh-4*chi**2*nh**3/3-2*comm
    phase8=phase(pH,aH,nH,ordered)
    characteristic=-2*s*pk+2*q*s**2*ka-4*chi**2*x*q**2*s**3/3
    assert sy.expand(phase8-characteristic)==0
    # A source zJ at the start adds J.fH to the ordered integral per unit z.
    z,pJ,aJ,nJ,Jk=sy.symbols('z pJ aJ nJ Jk')
    sourced=phase(pH+z*pJ,aH+z*aJ,nH+z*nJ,ordered+z*(nJ*aH-aJ*nH))+2*z*Jk
    numerator=-sy.diff(sourced,z).subs(z,0)/2
    residual=2*s*ka-2*chi**2*x*q*s**2
    assert sy.expand(numerator-(pJ-Jk+nJ*residual))==0
    # Complete the transverse square. Differentiate at fixed h before x=s/h.
    h=sy.Symbol('h')
    linear=sy.diff(phase8,ka)
    mean_ka=chi**2*linear/(2*h)
    field_phase=phase8.subs({pk:0,ka:0})+chi**2*linear**2/(4*h)
    longitudinal=-sy.diff(field_phase,x)/(2*h)
    assert sy.expand(residual.subs(ka,mean_ka).subs(h,s/x))==0
    assert sy.expand(longitudinal.subs(h,s/x)-chi**2*s**2*x*q*(2-3*x)/3)==0
    assert sy.expand(field_phase.subs(h,s/x)+chi**2*x*q**2*s**3/3)==0
    # The rotated right vertex precedes the endpoint spin factor in (8).
    f=chi*(ng*ag.T-ag*ng.T)*eta
    rotation=I+2*s*f+2*s**2*f**2
    spin_derivative=sy.zeros(4)
    for i in range(4):
        vertex=sum((rotation[i,j]*g[j] for j in range(4)),sy.zeros(4))
        assert (vertex*(I-chi*nH*N)-U*g[i]*V).applyfunc(sy.expand)==sy.zeros(4)
        spin_derivative-=eta[i,i]*g[i]*n*vertex*chi*N
    assert spin_derivative.applyfunc(sy.expand)==sy.zeros(4)

test_one_interval_characteristic()
print('Symbolic one-interval characteristic and spin factors (8), (6) passed',flush=True)
r=q*p+q*x*s*chi*a-chi**2*s**2*x*q*(2-3*x)*n/3
expr=sy.expand(sum(eta[i,i]*sy.trace((I+p)*g[i]*(I+r)*U*g[i]*V) for i in range(4))/2)
assert sy.expand(expr-4*(1+x+2*q*(3-2*x)*chi**2*s**2/3))==0
l,j,k,G,lam=sy.symbols('l j k G lambda')
R=I+q*p-l*a+j*g[2]+n*k
free_fourier=[]
for axis,L in enumerate([-l*n-x*a,-j*n+x*g[2]]):
    ex=sy.expand(sy.trace((I+p)*L*R*U*L*V)/2)
    want=2*chi*l*s*x**3+2*k*x**2-2*x**3
    want+=4*j**2 if axis else 4*l**2+8*chi*l*s*x*q
    assert sy.expand(ex-want)==0
    # k multiplies slash(n) in R and contains -k_+. Differentiate the
    # coefficient before fixing the null momentum at x in the Fourier delta.
    coeff=-sy.diff(ex,k).subs(x,lam)
    assert coeff==-2*lam**2
    correction=sy.I*sy.diff(coeff,lam).subs(lam,x)/(2*G)
    assert correction==-2*sy.I*x/G
    free=ex.subs({chi:0,k:0})
    free_fourier.append(free.subs({l**2:-sy.I/(2*G),j**2:-sy.I/(2*G)})+correction)
print('Clifford identities, external projectors and one-loop traces passed',flush=True)
u,h,e=sy.symbols("u h e", real=True)
t=h*(1-u);s=h*u
d=h*u*(1-u)
# z components contravariant; f= n a - a n
met=eta
f=(ng*ag.T-ag*ng.T)*met*e
Q=sy.eye(4)-h*d*f**2/3
# covariant momentum operator i partial - f z/2
A=sy.eye(4)/(2*s)-f/2+s*f**2/6
B=sy.eye(4)/(2*t)-f/2+t*f**2/6
C=-2*sy.I*d*sy.expand(A*Q*met*B.T)
X=I-s*e*N;Y=I-t*e*N
out=sy.zeros(4)
for i in range(4):
 for j in range(4):
  expr=sy.trace(g[i]*X*g[j]*Y)
  for k in range(4):
   for l in range(4):
    if C[k,l]!=0:expr-=met[k,k]*met[l,l]*C[k,l]*sy.trace(g[i]*g[k]*X*g[j]*g[l]*Y)
  out[i,j]=sy.factor(sy.cancel(expr)/4)
beta=u*(1-u)
constant=met*(1-sy.I/h)+(f*f*met)*(-2*beta*h*h+2*sy.I*h*(beta-sy.Rational(1,3)))
assert ((out+out.subs(e,-e))/2-constant).applyfunc(sy.cancel)==sy.zeros(4)
assert sy.expand(-2*sy.diff(beta*(1-2*u),u)/3-4*beta+sy.Rational(2,3))==0
def slash(z):return sum([met[j,j]*z[j]*g[j] for j in range(4)],sy.zeros(4))
k=sy.Matrix(sy.symbols('k0:4'))

def test_free_rank_one_moment():
    # Wick average at xp with covariance i*eta/(2G). Through degree three
    # the Taylor expansion has only the mean and one covariance contraction.
    mean=dict(zip(k,(x,0,0,0)))
    def average(poly):
        assert sy.Poly(poly,*k).total_degree()<=3
        box=sum(eta[i,i]*sy.diff(poly,k[i],2) for i in range(4))
        return sy.expand((poly+sy.I*box/(4*G)).subs(mean))

    pk=k[0]
    nk=(ng.T*eta*k)[0]
    assert average(pk*nk**2)==x**3+sy.I*x/G
    for i,via_fourier in enumerate(free_fourier,1):
        axis=sy.eye(4)[:,i]
        ell=ng*(axis.T*eta*k)[0]-axis*nk
        sl=slash(ell)
        trace=sy.trace((I+p)*sl*(I+p-slash(k))*sl)/2
        assert sy.expand(trace-4*ell[0]**2+2*pk*nk**2)==0
        moment=average(trace)
        assert moment==via_fourier
        assert moment==-2*sy.I/G-2*x**3-2*sy.I*x/G
        assert sy.expand(moment-(-2*sy.I*(1+x)/G-2*x**3))==0

test_free_rank_one_moment()
print('Symbolic free-Gaussian rank-one moments and Fourier derivative (20), (22) passed',flush=True)
L=slash(sy.expand(A*2*d*Q*k))*X
R=slash(sy.expand(B*2*d*Q*k))*Y
K=(k.T*met*k)[0]
K2=(k[0]-k[3])**2*e**2
beta=u*(1-u)
H=h*beta*K-h**3*beta**2*K2/3
F2=f*f*met
ag[1]=0;ag[2]=1
ff=(ng*ag.T-ag*ng.T)*met*e
want=2*beta*(met*K-k*k.T)+2*h**2*beta*((1-beta)*(f*k)*(f*k).T+(1+2*beta)*(ff*k)*(ff*k).T)/3
extra=met*sy.diff(H,h)+F2*(-2*beta*h*h*sy.diff(H,h)-2*h*beta*(1-2*u)*sy.diff(H,u)/3)
for i in range(4):
 for j in range(4):
  evalij=sy.expand(-sy.trace(g[i]*L*g[j]*R)/4)
  eq=sy.factor((evalij+evalij.subs(e,-e))/2+extra[i,j]-want[i,j])
  assert eq==0,(i,j,eq)
print('Full symbolic polarization identity (18)-(19) passed',flush=True)
assert Fraction(2,3)*(-Fraction(3,4)+Fraction(3,16))==-Fraction(3,8)
# 4*pi times the projected coefficients of the logarithm, with f1 factored out
assert Fraction(-8*3*2,4)+4==-8
# Conservative bounds in the fixed witness argument, in units of pi times chi^(-2/3).
assert 400**3 < (10**4)**2
assert 10**5 * 10**5 * 10**5 < 10**16
assert Fraction(2,3)-2*Fraction(18,400)-Fraction(1,100) > Fraction(1,2)
assert Fraction(2,10**5)*(Fraction(1,9)+Fraction(2,3)*(8*3+1)+2)<Fraction(1,100)
def angular():
    d1,d2,b,v,w=sy.symbols('d1 d2 b v w')
    G=sy.Matrix([[d1+v,b],[b,d2+w]])
    assert G.det()==(d1+v)*(d2+w)-b**2 or sy.expand(G.det()-(d1+v)*(d2+w)+b**2)==0
    a,c=sy.symbols('a c')
    for C in [sy.Matrix([[1,0],[1,1],[1,0]]),sy.Matrix([[1,0],[1,1],[0,1]])]:
        T=sy.diag(a,b,c)
        G=sy.diag(v,w)+C.T*T*C
        D=C.T*T*sy.ones(3,1)
        X=G.adjugate()*D
        assert (C.T*T*(G.det()*sy.ones(3,1)-C*X)-sy.diag(v,w)*X).applyfunc(sy.expand)==sy.zeros(2,1)
        for i in range(2):
            for term in (X[i],G.det()-X[i]):
                assert min(sy.Poly(term,a,b,c,v,w).coeffs())>=0
    z,l,x,y=sy.symbols('z l x y')
    assert sy.cancel(sy.integrate((z-x*y)**2/x,(y,0,l))-x*l**3/12-l*(z-x*l/2)**2/x)==0
angular()
print('Flow, variance and logarithmic normalization checks passed',flush=True)
# Generated translation moments, embedded with the imaginary unit in the exact coefficient domain.
img=QQ_I(0,1)
def A(a,b,c,v,w,F,unit=1):
 t0=a + c
 t1=t0 + v
 t2=1/t1
 t3=t0*t2
 t4=1 - t3
 t5=a**2
 t6=t4*t5
 t7=F*t6
 t8=a*t4
 t9=c*t4
 t10=-t8 - (1*unit/2)*t9
 t11=2*F*c*t10 - t7
 t12=c**2
 t13=t4**2
 t14=t10**2 + ((1*unit/12))*t12*t13
 t15=F**2
 t16=c*t15
 t17=t16*t3
 t18=a**3
 t19=t13*t15
 t20=t18*t19
 t21=4*a
 t22=((1*unit/2))*t3
 t23=a*t2
 t24=c*t2
 t25=-t23 - (1*unit/2)*t24 + 1
 t26=F*c
 t27=F*t21*(1 - (1*unit/2)*t23) + 4*t25*t26
 t28=((1*unit/2))*t2
 t29=t11*t28
 t30=t14*t24
 t31=2*t15*t30
 t32=t2*t20
 t33=((2*unit/3))*t32
 t34=((1*unit/6))*t2
 t35=t34*t6 - (1*unit/2)*t8*(2 - t23)
 t36=t10*(-2*t23 - t24 + 2) + t12*t34*t4
 t37=8*t4
 t38=2*t5
 t39=F*t2
 t40=4*F*c*t25 - t38*t39
 t41=t0*t15*t18*t4/t1**2
 t42=-t8 - t9
 t43=-4*t10*t26 + 2*t7
 t44=2*F
 t45=-t28*t43 + t44*t8
 t46=4*t45
 t47=F*t46
 t48=2*t11*t2
 t49=a - c
 t50=16*t16
 t51=t15*t42
 t52=t39*t43
 return -t0**2*t2 + t11**2*t2 - 4*t14*t17 - (4*unit/3)*t20*t3,t1,-F*t37*t45*t49 - a*t13*t50 - 8*a*t15*t3*t35 - t0*t37*t51 + 16*t15*t30 - 8*t19*t5 + t2*t43*t46 + 16*img*t2 + t27*t48 - t3*t36*t50 + t3*t43*t44 + 6*t3 + ((16*unit/3))*t32 + t37*(2*a*t0*t15*t2*t35 + 2*c*t0*t15*t2*t36 - t22 - t27*t29 - t31 - t33 + (1*unit/2)) + t37*(2*t17*t36 + t19*t38 - t22 - t29*t40 - t31 - t33 + ((4*unit/3))*t41 + (1*unit/2)) - 4*t4*t49*t52 + 2*t4*(t16*t21 - 1) + t40*t48 - (16*unit/3)*t41 - t42*t47 + 2*t42*t52 + t47*t49 - 8*t51*t9 + 2
def Z(a,b,c,v,w,F,unit=1):
 t0=a + c
 t1=t0 + v
 t2=1/t1
 t3=t0*t2
 t4=1 - t3
 t5=a**2
 t6=F*t5
 t7=t4*t6
 t8=a*t4
 t9=c*t4
 t10=-t8 - (1*unit/2)*t9
 t11=2*F*c*t10 - t7
 t12=c**2
 t13=t4**2
 t14=t10**2 + ((1*unit/12))*t12*t13
 t15=4*t3
 t16=F**2
 t17=c*t16
 t18=t15*t17
 t19=a**3*t16
 t20=t13*t19
 t21=4*F
 t22=-c*t10*t21 + 2*t7
 t23=((1*unit/2))*t2
 t24=t22*t23
 t25=2*F
 t26=-t24 + t25*t8
 t27=t26**2
 t28=((1*unit/2))*t3
 t29=2*t16
 t30=c*t2
 t31=a*t2
 t32=t31 - 1
 t33=-(1*unit/2)*t30 - t32
 t34=t2*t6
 t35=-4*F*c*t33 + 2*t34
 t36=-t2*t35
 t37=((1*unit/2))*t11
 t38=t14*t30
 t39=t29*t38
 t40=t2*t20
 t41=((2*unit/3))*t40
 t42=2*t31 - 2
 t43=-t30 - t42
 t44=t2*t4
 t45=((1*unit/6))*t44
 t46=t10*t43 + t12*t45
 t47=t1**(-2)
 t48=t19*t4*t47
 t49=c*t29*t3*t46 + ((4*unit/3))*t0*t48 + t13*t29*t5 - t28 - t36*t37 - t39 - t41 + (1*unit/2)
 t50=((1*unit/4))*img
 t51=t26*t49 - t50*(t2*t35 - t21*t31)
 t52=img*t23
 t53=t26*t52
 t54=-t8 - t9
 t55=-t30 - t32
 t56=((1*unit/2))*img*t55
 t57=t26*t4*t56
 t58=t27 - t52
 t59=((1*unit/2))*t31
 t60=t2*(a*t21*(1 - t59) + c*t21*t33)
 t61=2 - t31
 t62=t45*t5 - (1*unit/2)*t61*t8
 t63=2*a*t0*t16*t2*t62 + 2*c*t0*t16*t2*t46 - t28 - t37*t60 - t39 - t41 + (1*unit/2)
 t64=t4*t49 + t52
 t65=t4*t64
 t66=-t21*t32
 t67=t26*t49 - t50*(-t36 + t66)
 t68=8*F
 t69=-t2*t35*t4*t50 - t24*t64
 t70=img*t2
 t71=-t24*t58 - t26*t70
 t72=4*t16
 t73=8*t16
 t74=((1*unit/6))*t47
 t75=a*t16
 t76=t2*t22
 t77=t68*t69
 t78=16*t13*t56 + 16*t54*(t4*t52 + t65)
 return -t0**2*t2 + t11**2*t2 - t14*t18 - (4*unit/3)*t20*t3,t1,img*F*t0*t22*t47 + 4*F*t0*t71 + img*F*t22*t47*t54 + 4*F*t54*t71 + 8*F*(t54*(t4*t51 + t53) + t57) + 8*a*t0*t16*t2*t62 - a*t77 + 8*c*t0*t16*t2*t46 - c*t77 + 8*t0*t16*t4*t54*t58 + 8*t0*t16*t4*t54 - 2*t11*t60 - img*t15*t16*t4*t54 - t15 - t17*t78 + 2*t2*t22*t67 + 16*img*t2 - t22*t25*t3 - t25*t54*t76 - 2*img*t26*(-t60 + t66) - 8*t27 - t38*t73 + 16*t4*t49 + 2*t4*t58 - 3*t4*t70 + 2*img*t4*(-t15*t75*(t5*t74 - t59*t61) - t18*(t12*t74 + t33*t43) + t30*t46*t73 + t31*t62*t72 - t42*t72*t8 + ((8*unit/3))*t48 + t60*(2*F*c*t33 - t34)) - (8*unit/3)*t40 - 4*t49*t70 - 2*t51*t76 + 4*t58*t63 - 8*t63*t64 - 2*t63*t70 - 4*t65 - t68*(t54*(t4*t67 + t53) + t57) - t68*(-t22*t44*t50*t55 + t54*t69) - t75*t78 - 4
def R(a,b,c,v,w,F,unit=1):
 t0=a + c
 t1=b + t0
 t2=b*c
 t3=a*b + a*w + b*v + b*w + c*w + t2 + v*w
 t4=1/t3
 t5=b*t4
 t6=t1 + v
 t7=t5*t6
 t8=t1*t5 - t7
 t9=b**2
 t10=t4*t9
 t11=b + w
 t12=t11*t4
 t13=t1*t12
 t14=t10 - t13
 t15=-t14
 t16=t14 + 1
 t17=a**2
 t18=F*t17
 t19=a*t16
 t20=t16 + t8
 t21=b*t20
 t22=-t19 - (1*unit/2)*t21
 t23=2*F
 t24=b*t23
 t25=c*t16
 t26=t19 + t21
 t27=-(1*unit/2)*t25 - t26
 t28=c*t23
 t29=-t16*t18 + t22*t24 + t27*t28
 t30=t10*t23
 t31=-t11*t29*t4 + t22*t30
 t32=-t31
 t33=t29*t5
 t34=t23*t7
 t35=t22*t34 - t33
 t36=((1*unit/12))*t9
 t37=t20**2*t36 + t22**2
 t38=b*t37
 t39=-t14 - t8
 t40=F**2
 t41=4*t40
 t42=t39*t41
 t43=t16**2
 t44=c**2
 t45=((1*unit/12))*t44
 t46=t27**2 + t43*t45
 t47=c*t41
 t48=t15*t47
 t49=a**3
 t50=t40*t43
 t51=t49*t50
 t52=((4*unit/3))*t15
 t53=-t26
 t54=t40*t53**2
 t55=-t23*t53 - t31
 t56=t4*t6
 t57=b*(t5 - t56)
 t58=-t12 + t5
 t59=((1*unit/2))*t58
 t60=-t58
 t61=2*t5
 t62=t12 + t56 - t61
 t63=b*t62
 t64=a*t60
 t65=t64 - 1
 t66=-(1*unit/2)*t63 - t65
 t67=c*t60
 t68=t63 + t65
 t69=-t18*t60 + t24*t66 + t28*(-(1*unit/2)*t67 - t68)
 t70=t11*t4*t69 - t30*t66
 t71=((1*unit/2))*t29
 t72=((1*unit/2))*t32
 t73=t17*t50
 t74=F*b
 t75=t22*t74
 t76=t75*(t34*t66 - t5*t69)
 t77=t35*t74
 t78=t66*t77
 t79=t16*t17
 t80=-2*t11*t4 + t61
 t81=-t80
 t82=((1*unit/2))*t60*t79 + ((1*unit/12))*t79*t81
 t83=2*t40
 t84=a*t15
 t85=-t62
 t86=t38*t83
 t87=2*t64 - 2
 t88=2*t12
 t89=t20*t36
 t90=t22*(-t63 - t87) + t89*(-4*t5 + 2*t56 + t88)
 t91=b*t39
 t92=t83*t91
 t93=c*t83
 t94=t46*t58
 t95=t16*t45*t81 + t27*(-2*t63 - t67 - t87)
 t96=t15*t93
 t97=t51*t58
 t98=t1*t59 + ((1*unit/2))*t57 - t69*t72 - t70*t71 + 2*t73 - t76 - t78 + t82*t83*t84 + t85*t86 + t90*t92 + t93*t94 + t95*t96 + ((2*unit/3))*t97 + (1*unit/2)
 t99=img*t81
 t100=F*t22
 t101=2*F*a*t16 + F*b*t22*t4*t6 - t10*t100 - t100*t57 + ((1*unit/2))*t11*t29*t4 - t29*t59 - (1*unit/2)*t33
 t102=b*t60
 t103=a*t12
 t104=((1*unit/2))*t102 + t103
 t105=-t104
 t106=t105*t24
 t107=c*t12
 t108=t103 - 1
 t109=t102 + t108
 t110=-(1*unit/2)*t107 - t109
 t111=t110*t28
 t112=t106 + t111 - t12*t18
 t113=t105*t30 - t112*t12
 t114=-t113
 t115=((1*unit/2))*t13
 t116=t112*t5
 t117=t105*t34
 t118=-t116 + t117
 t119=a*t88
 t120=t102 + t119
 t121=t81*t89
 t122=-t120*t22 + t121
 t123=2*t102 + t119 - 2
 t124=-t107 - t123
 t125=((1*unit/6))*t12
 t126=t124*t27 + t125*t16*t44
 t127=t40*t46
 t128=c*t127*t88
 t129=t12*t51
 t130=((2*unit/3))*t129
 t131=t16*t49
 t132=t131*t40
 t133=((1*unit/2))*t10 - t105*t77 - t112*t72 - t114*t71 - t115 - t118*t75 + t12*t132*t52 + t122*t92 + t126*t96 - t128 - t130 + 2*t54 + t58*t86 + (1*unit/2)
 t134=4*F
 t135=t23*t57
 t136=((1*unit/4))*img
 t137=t101*t133 - t136*(-t103*t134 + t105*t135 + t112*t58 + t113 + t116 - t117)
 t138=((1*unit/2))*img
 t139=t12*t138
 t140=t101*t139
 t141=-t25 - t26
 t142=t101*t16
 t143=-t107 - t109
 t144=t138*t143
 t145=16*F
 t146=((1*unit/2))*t103
 t147=1 - t104
 t148=t147*t24
 t149=a*t23*(1 - t146) + t111 + t148
 t150=-t12*t149 + t147*t30
 t151=-t150
 t152=t149*t5
 t153=t147*t34
 t154=-t152 + t153
 t155=2 - t103
 t156=t125*t79 - (1*unit/2)*t155*t19
 t157=2 - t120
 t158=t121 + t157*t22
 t159=2*a*t15*t156*t40 + 2*b*t158*t39*t40 + 2*b*t37*t40*t58 + 2*c*t126*t15*t40 - t115 - t128 - t130 - t147*t77 - t149*t72 - t151*t71 - t154*t75 + ((1*unit/2))*t4*t9 + (1*unit/2)
 t160=16*t159
 t161=((1*unit/4))*t99
 t162=t101*t55 - t161
 t163=8*t32
 t164=t16*t162
 t165=t101*t16*t32 - t16*t161
 t166=t2*t41
 t167=a*t47
 t168=-4*t166 + 4*t167 + 4
 t169=4*a*c*t40 - t166 - 1
 t170=4*t20
 t171=4*t58
 t172=t139*t20
 t173=-t172 + t20*t32*t55
 t174=8*t16
 t175=t136*t80
 t176=t16*t98 - t175
 t177=t16*t176
 t178=t10*t134
 t179=-2*t12*t69 + t178*t66
 t180=-t136*(-t134*t68 + t179) + t55*t98
 t181=8*t29
 t182=img*t80
 t183=t175*t55
 t184=t138*(-t67 - t68)
 t185=t133*t20 - t175
 t186=t105*t178 - t112*t88
 t187=t136*t20
 t188=t185*t32 - t186*t187
 t189=img*t20
 t190=32*t16
 t191=t16*t99
 t192=-t108*t134 + t135*t147 + t149*t58 + t150 + t152 - t153
 t193=t136*t16
 t194=c*t145
 t195=t145*t32
 t196=t145*t55
 t197=-b
 t198=t0 + t197
 t199=8*F
 t200=t199*(-t140 - t161*t55 + t162*t32)
 t201=a - b - c
 t202=t101*t199
 t203=4*t133
 t204=t11**2/t3**2
 t205=((1*unit/6))*t204
 t206=b*t171*t40
 t207=8*t107
 t208=2*img
 t209=t208*t55
 t210=t101*t208
 t211=-t109*t134 + t147*t178 - t149*t88
 t212=a + t197
 t213=a - c
 t214=32*t40
 t215=t212*t214
 t216=img*t12
 t217=64*c
 t218=t38*t40
 t219=t15*t40
 t220=F*t190*t213
 t221=t214*t91
 t222=t141*t25
 t223=t141*t40
 t224=t20*t55
 t225=t145*t198
 t226=16*c
 t227=t223*t226
 t228=t212*t43
 t229=b*t145
 t230=t22*t229
 t231=t229*t35
 t232=16*t40
 t233=t23*t99
 t234=t233*t55
 t235=t233*t32
 t236=t212*t224
 t237=t101*t141
 t238=32*F**3
 t239=t134*t216
 return 2*F*b*t22*t35 + b*t8 - t1*t15 + t29*t32 - t38*t42 - t46*t48 - t51*t52,t3,F*t174*t236 - a*t217*t50 + c*t214*(t141*(-t16*t175 + t177) + t184*t43) - c*t228*t237*t238 - t0*t190*t223 - t0*t195 + t1*t171 - 24*t10 + t101*t201*t239 + 16*t101*t32 + 16*t101*t55 + t105*t231 + 64*t107*t127 + t112*t163 + t114*t181 + t118*t230 - (64*unit/3)*t12*t131*t219 - t122*t221 - t126*t217*t219 + ((64*unit/3))*t129 + 24*t13 + t133*t190 - 16*t133*t20 - t137*t163 + t141*t191*t198*t41 - t141*t195 - t141*t196 - t141*t200 + t141*t202 + t141*t234 + t141*t235 + t142*t145*t201 + t142*t225 + t145*t188*t212 + t145*(t141*t188 + t143*t189*t72) - t145*(t141*(t137*t16 + t140) + t142*t144) + t145*(t141*(t16*t180 - t183) + t16*t184*t55) + t147*t231 + t149*t163 + t151*t181 + t154*t230 - t156*t214*t84 - t158*t221 - 8*t159*t162 + t159*t190 + 2*t159*t99 - 2*t16*t182 - 32*t16*t98 + t160*t185 - t160*t20 + t163*t180 - 16*t164*t198*t223 - 4*t164 - t165*t168 - t165*t227 + t168*t173 - t169*t170 + t169*t189*t88 - t169*t191 - img*t170*(-b*t42*(t105*t157 + t36*t60*t81) + t103*t156*t41 + t106*t154 + t112*t151 + t114*t149 + t118*t148 - t122*t206 + t123*t41*t53 + t126*t207*t40 + ((8*unit/3))*t132*t204 - t158*t206 - t41*t84*(-t146*t155 + t17*t205) - t48*(t110*t124 + t205*t44)) + t173*t227 + t174*(t167 - 1) + 8*t177 - t179*t209 - t182*t203 + 16*t182 + t186*t210 - t189*t207*t223 + t191 + t192*t209 + t194*(t176*t32 - t179*t193) - t194*(t140 + t142*t159 - t192*t193) + t194*(t159*t20*t55 - t183 - t187*t211) - t195*t20*t201 + t196*t213 - t198*t200 + t198*t235 + t20*t215*t25 + t20*t227 - t201*t202 - t201*t234 - t202*t228 + t203*t99 + t210*t211 - t214*t222 + t215*(t141*(t16*t185 + t172) + t144*t16*t20) - 8*t216*t98 + 64*t216 - 64*t218*t58 + 16*t218*t85 + t219*t226*t95 + t220*t32 - t220*t55 + t222*t236*t238 + t222*t41*t99 - t224*t225 + t226*t40*t94 + t232*t82*t84 + t232*t90*t91 - t237*t239 - 4*t29*t70 - 32*t32*t55 - 4*t32*t69 - 32*t54 + 4*t57 + 16*t73 - 8*t76 - 8*t78 + ((16*unit/3))*t97 - 16*t99 + 12
def X(a,b,c,v,w,F,unit=1):
 t0=a + b
 t1=b + c
 t2=a*b
 t3=a*c
 t4=b*c
 t5=a*w + b*v + b*w + c*v + t2 + t3 + t4 + v*w
 t6=1/t5
 t7=b*t6
 t8=t1*t7
 t9=t1 + w
 t10=t6*t9
 t11=t0*t10
 t12=-t11 + t8
 t13=-t12
 t14=t0*t7
 t15=t0 + v
 t16=t15*t6
 t17=t1*t16
 t18=t14 - t17
 t19=-t18
 t20=t12 + 1
 t21=a*t20
 t22=t18 + t20
 t23=b*t22
 t24=((1*unit/2))*t23
 t25=-t21 - t24
 t26=2*F
 t27=b*t26
 t28=t18 + 1
 t29=c*t28
 t30=t21 + t23
 t31=-(1*unit/2)*t29 - t30
 t32=c*t26
 t33=t25*t27 + t31*t32
 t34=t33*t7
 t35=a**2
 t36=F*t35
 t37=2*F*b*t25 - t20*t36
 t38=-t34 + t37*t6*t9
 t39=t37*t7
 t40=-t15*t33*t6 + t39
 t41=-t40
 t42=b**2
 t43=((1*unit/12))*t42
 t44=t22**2*t43 + t25**2
 t45=-t12 - t18
 t46=F**2
 t47=4*t46
 t48=b*t47
 t49=t45*t48
 t50=c**2
 t51=((1*unit/12))*t50
 t52=t28**2*t51 + t31**2
 t53=c*t19
 t54=t47*t53
 t55=a**3
 t56=t20**2
 t57=t46*t56
 t58=t55*t57
 t59=((4*unit/3))*t13
 t60=-t16 + t7
 t61=((1*unit/2))*t33
 t62=-t10 + t7
 t63=((1*unit/2))*t37
 t64=2*F*a*t20 + ((1*unit/2))*t15*t33*t6 - (1*unit/2)*t34 + ((1*unit/2))*t37*t6*t9 - (1*unit/2)*t39 - t60*t61 - t62*t63
 t65=-t60
 t66=b*t65
 t67=t2*t6
 t68=-(1*unit/2)*t66 + t67
 t69=t27*t68
 t70=t36*t7 + t69
 t71=((1*unit/2))*t38
 t72=c*t16
 t73=-t66
 t74=t67 + t73 + 1
 t75=-(1*unit/2)*t72 + t74
 t76=t32*t75 + t69
 t77=((1*unit/2))*t41
 t78=-t16*t76 + t7*t70
 t79=-t78
 t80=-t10*t70 + t7*t76
 t81=-t80
 t82=-t30
 t83=t82**2
 t84=2*t67
 t85=2*t7
 t86=-2*t15*t6 + t85
 t87=-t86
 t88=t22*t43
 t89=t25*(t73 + t84) + t87*t88
 t90=-t72
 t91=((1*unit/6))*t50
 t92=t28*t91
 t93=t16*t92 + t31*(-2*t66 + t84 + t90 + 2)
 t94=2*t16
 t95=t20*t46*t55*t7
 t96=((1*unit/2))*b*t0*t6 + 2*b*t44*t46*t60 + 2*b*t45*t46*t89 + ((2*unit/3))*b*t46*t55*t56*t6 + 2*c*t19*t46*t93 - c*t46*t52*t94 - (1*unit/2)*t17 + 2*t46*t83 - t59*t95 - t61*t79 - t63*t81 - t70*t71 - t76*t77 + (1*unit/2)
 t97=4*F
 t98=((1*unit/4))*img
 t99=img*t7
 t100=((1*unit/2))*t64
 t101=t100*t99
 t102=-t101 + t20*(t64*t96 - t98*(t60*t76 + t62*t70 + t67*t97 + t78 + t80))
 t103=-t29 - t30
 t104=img*t20*(t74 + t90)
 t105=16*F
 t106=a*t10
 t107=-t62
 t108=b*t107
 t109=t106 - 1
 t110=t27*(-(1*unit/2)*t108 - t109)
 t111=a*t26*(1 - (1*unit/2)*t106) + t110
 t112=t108 + t109
 t113=t110 + t32*(((1*unit/2))*b*c*t6 - t112)
 t114=-t10*t111 + t113*t7
 t115=-t114
 t116=t111*t7 - t113*t16
 t117=-t116
 t118=1 - (1*unit/2)*t106
 t119=t20*t35
 t120=((1*unit/6))*t10
 t121=-t118*t21 + t119*t120
 t122=2*t46
 t123=a*t13
 t124=t122*t123
 t125=b*t46
 t126=2*t125
 t127=t126*t44
 t128=2*t106 - 2
 t129=-t108 - t128
 t130=-2*t6*t9 + t85
 t131=-t130
 t132=t129*t25 + t131*t88
 t133=t126*t45
 t134=-b*c*t6
 t135=-2*t108 - t128 - t134
 t136=t135*t31 - t7*t92
 t137=t122*t53
 t138=t4*t6
 t139=t122*t52
 t140=-(2*unit/3)*t10*t58 - (1*unit/2)*t11 - t111*t71 - t113*t77 - t115*t63 - t117*t61 + t121*t124 + t127*t62 + t132*t133 + t136*t137 + t138*t139 + ((1*unit/2))*t8 + (1*unit/2)
 t141=t28*t98
 t142=-t101 + t140*t28*t64 - t141*(-t109*t97 + t111*t62 + t113*t60 + t114 + t116)
 t143=t28*t64
 t144=-(1*unit/2)*t112 - (1*unit/2)*t134
 t145=t0*t62
 t146=t1*t60
 t147=t10 + t16 - t85
 t148=b*t147
 t149=a*t107
 t150=t149 - 1
 t151=-(1*unit/2)*t148 - t150
 t152=c*t65
 t153=t148 + t150
 t154=-(1*unit/2)*t152 - t153
 t155=t151*t27 + t154*t32
 t156=2*F*b*t151 - t107*t36
 t157=-t155*t7 + t156*t6*t9
 t158=t15*t155*t6 - t156*t7
 t159=t35*t57
 t160=((1*unit/2))*t107
 t161=((1*unit/12))*t131
 t162=t119*t160 + t119*t161
 t163=-t147
 t164=2*t149 - 2
 t165=-t148 - t164
 t166=2*t10
 t167=t166 - 4*t7 + t94
 t168=t165*t25 + t167*t88
 t169=c*t60
 t170=2*t148 + t164
 t171=-t152 - t170
 t172=t51*t87
 t173=t171*t31 + t172*t28
 t174=t58*t62
 t175=t124*t162 + t127*t163 + t133*t168 + t137*t173 + t139*t169 + ((1*unit/2))*t145 + ((1*unit/2))*t146 - t155*t77 - t156*t71 - t157*t63 - t158*t61 + 2*t159 + ((2*unit/3))*t174 + (1*unit/2)
 t176=t86*t98
 t177=t175*t28 - t176
 t178=t35*t7
 t179=t123*t47
 t180=t168*t48
 t181=t163*t48
 t182=t169*t47
 t183=16*t20
 t184=-t176 + t22*t96
 t185=-t26*t82 - t40
 t186=8*t38
 t187=t185*t186
 t188=4*img
 t189=t130*t188
 t190=4*t37
 t191=4*t38
 t192=4*t41
 t193=4*t33
 t194=t4*t47
 t195=t3*t47
 t196=t188*t87
 t197=t131*t188
 t198=8*t140*t28
 t199=8*t20
 t200=8*t22
 t201=t175*t185 - t98*(-t153*t97 - t155*t94 + t156*t85)
 t202=img*t6
 t203=t202*t24
 t204=32*t125
 t205=img*t28
 t206=b*t105
 t207=t155*t85 - t156*t166
 t208=-c
 t209=a + t208
 t210=t105*t209
 t211=a - t1
 t212=F*t186
 t213=t211*t212
 t214=t103*t212
 t215=8*F
 t216=t185*t215
 t217=t0 + t208
 t218=t215*t64
 t219=t103*t218
 t220=t185*t64 - t87*t98
 t221=t185*t98
 t222=t101 - t131*t221 + t220*t38
 t223=16*t125
 t224=t209*(-t131*t141 + t28*t38*t64)
 t225=16*t46
 t226=t103*t225
 t227=c*t22
 t228=a - b
 t229=c + t228
 t230=F*t199
 t231=t230*t64
 t232=t185*t230
 t233=F*t185*t200
 t234=t212*t22
 t235=t143*t215
 t236=t123*t225
 t237=t223*t44
 t238=t223*t45
 t239=t225*t52
 t240=t225*t53
 t241=t183*t209
 t242=t103*t46
 t243=t241*t242
 t244=t1*t28
 t245=t185*t22
 t246=t183*t242
 t247=t209*t28
 t248=t202*t42
 t249=t22*t226
 t250=((16*unit/3))*t58
 t251=t197*t247
 t252=t20*t209
 t253=t196*t252
 t254=32*F**3*t103*t23
 return -t0*t13 - t1*t19 + t33*t41 + t37*t38 - t44*t49 - t52*t54 - t58*t59,t5,-t10*t250 - t102*t206 + t103*t105*t222 + t103*t204*(t203 + t245*t38) + t103*t216 - t103*t231 - t103*t232 - t103*t233 + t103*t235 - t105*(t100*t104 + t102*t103) - t105*(t103*t142 + img*t143*t144) - 4*t11 - t111*t191 - t113*t192 - t115*t190 - t117*t193 + t121*t236 + t125*t220*t241 - t125*t251 + t125*t253 - (32*unit/3)*t13*t95 + 2*t130*t205 + t132*t238 + t136*t240 + t138*t239 + 4*t14 - 16*t140*t177 + t140*t200 - t142*t206 + 4*t145 + 4*t146 - t155*t192 - t156*t191 - t157*t190 - t158*t193 + 16*t159 + t162*t236 + t163*t237 + t168*t238 + t169*t239 - 4*t17 + t173*t240 + ((16*unit/3))*t174 + t175*t199 + 8*t175*t28 + 32*t175*t99 + t183*t227*t228*t46 - t183*(t175*t96 - t98*(8*b*t20*t35*t46*t6 + ((8*unit/3))*b*t20*t46*t55*t6*t62 + 4*c*t15*t173*t46*t6 + t155*t79 + t156*t81 + t157*t70 + t158*t76 - t162*t47*t67 + t170*t47*t82 - t179*(-t160*t178 - t161*t178) - t180*t60 - t181*t89 - t182*t93 - t49*(t165*t68 + t167*t43*t65) - t54*(t16*t172 + t171*t75))) - 8*t184*t20 - t185*t188*t207 + t185*t252*t254 - 8*t185*t64 - t186*t64 + t187*t22 - t187 + t188*t28*(-a*t121*t47*t62 - 4*a*t128*t20*t46 + 4*a*t162*t46*t6*t9 + t111*t157 + t113*t158 + t115*t156 + t117*t155 - t132*t181 - t136*t182 - t138*t173*t47 - t179*(t107*t120*t35 - t118*t149) - t180*t62 - t49*(t129*t151 + t131*t147*t43) - t54*(t135*t154 - t65*t7*t91)) - t188*t86 + t189*t96 - t189 - t190*t81 - t191*t70 - t192*t76 - t193*t79 + t196 + t197 - t198*t22 + t198 + t199*t96 - 4*t20*(4*a*b*t46 - t194 - 1) + 16*t201*t38 + 16*t202*t23 - t204*(t103*(t184*t20 - t203) + ((1*unit/2))*t104*t22) - t204*(t103*(-t130*t141 + t140*t22*t28 - t203) + t144*t205*t22) + t206*t222 + t209*t230*t245 - t21*t225*t244 + t210*(-t130*t221 + t20*t201) - t210*(-t141*t207 + t177*t38) - t211*t232 + t213*t28 + t213 + t214*t22 + t214*t28 + t214 + t216*(a + t1) + t217*t218 - t217*t233 + t217*t235 + t217*t249*t28 + t218*t248 + t219*t99 + t219 + 8*t22*t96 - 4*t22*(t194 + t195 - 1) + t220*t243 - t223*t224 - t224*t226 - t226*t227 + t226*t244 + t227*t246 - t229*t231 + t229*t234 - t234*t247 + t237*t60 + t237*t62 + t238*t89 - t239*t72 + t240*t93 + t242*t251 - t242*t253 + t243 - t244*t246 - t247*t254*t38 + t248*t249 + t250*t7 + 4*t28*(t195 + t2*t47 + 1) + 16*t46*t83 + 4*t8 - 16*t99 - 4

def test_moments():
    field0,t=field("t",QQ_I)
    o=field0.one
    def vanishes(f):
        if f==0:return True
        return min(i[0] for i in f.numer)>min(i[0] for i in f.denom)
    def one(s,v,F):
        x=s/(s+v);Q=1-x
        return -s*x-F**2*x*Q**2*s**3/3,4*(1+x+2*Q*(3-2*x)/3*F**2*s**2)
    for F in (o*0,o,o*3/2):
        for m in [1,3]:
            v=o*(3+m)
            a=o*m;c=o*2
            b=t*m;w=t*2
            x=b/(b+w)
            args=(a,b,c,v,w,F,o)
            ha,ua,na=A(*args)
            hz,uz,nz=Z(*args)
            hr,ur,nr=R(*args)
            assert vanishes(hr-ha)
            assert vanishes(ur/(b+w)-ua)
            assert vanishes(nr-(2+2*x)*na+2*(1-x)*nz)
            hx,ux,nx=X(a,b,t,v,w,F,o)
            ph,no=one(a,v,F)
            assert vanishes(hx-ph)
            assert vanishes(nx*(b+t+w)-2*img*no)
            hx,ux,nx=X(t,b,a,w,v,F,o)
            assert vanishes(hx-ph) and vanishes(nx*(b+t+w)-2*img*no)
            S=1/t
            v=m*S**(4 if F else 2)
            b=o*(m+1);w=o*3
            args=(S/(m+2),b,S*(m+1)/(m+2),v,w,F,o)
            hr,ur,nr=R(*args);ha,ua,na=A(*args);hz,uz,nz=Z(*args)
            ph,no=one(b,w,F)
            soft=-F**2*S**4/(3*v) if F else -S*S/v
            scale=8*F**2*S**2 if F else 4
            assert vanishes(hr-ph-soft)
            assert vanishes(ur/(v*(b+w))-1)
            assert vanishes(nr/scale-no)
            assert vanishes(na/scale-2) and vanishes(nz/scale)
test_moments()
print('Exact rational-function UV and soft limit tests passed',flush=True)
# The exact checker and the numerical module must use the same words.
assert (base/'moments.py').read_text().replace('1j','img').strip() in Path(__file__).read_text()

def check_ordering_and_ward():
    # Compose two translations plus their linear gauge potentials on a
    # characteristic, keeping independent a and n projections.
    ai,aj,ni,nj=sy.symbols('ai aj ni nj')
    ordered=-2*(ai*ni+aj*(2*ni+nj))
    combined=-2*(ai+aj)*(ni+nj)
    assert sy.expand(ordered-combined+2*(ni*aj-ai*nj))==0
    assert (I+p)*n*(I+p)*n*(I+p)==4*(I+p)
    # Vertex, electron, photon, insertion and Gaussian factors for M.
    j=sy.I
    def pref(vertices,electrons,photons,loops):
        return (j**vertices*j**electrons*(-j)**photons/(-j)*
                (-j)**(electrons+photons)*(-j)**loops)
    assert (pref(2,1,1,1),pref(4,3,2,2),-j*pref(2,2,1,1))==(1,-j,-j)
    assert -j**2*(j*(-j))**2*(-j)==-j  # closed loop, incl. Fermi sign
    assert ((-j)*(-j))*(-j)==j  # extra photon and loop
    assert (want*eta*k).applyfunc(sy.expand)==sy.zeros(4,1)
    assert (k.T*eta*want).applyfunc(sy.expand)==sy.zeros(1,4)
    M=sy.Symbol('M')
    assert sum([1,-2,1])==0 and sy.expand(1-2*M**2+(2*M**2-1))==0
    # Longitudinal Ward identity. Use A=S0^-1, C=Sk^-1, U=Sk.
    a,b,t=sy.symbols('a b t',commutative=False)
    ward=sy.expand((a-b)*t*(a-b)).subs({b*t:1,t*b:1})
    assert sy.expand(ward-a*t*a+2*a-b)==0
    assert sy.expand(ward-(a*t*a-a)-(b-a))==0
    v,r,gpart,pol=sy.symbols('v r gpart pol')
    mass=sy.exp(-j*r*r*v)
    scalar=-sy.cancel(sy.diff(v*mass,v)/mass)
    assert scalar==-1+j*r*r*v
    assert sy.expand(integral.ward_weight(v,r,gpart,pol)-scalar*gpart-j*v*pol)==0
    assert sy.cancel(K/(K-r**2)**2-1/(K-r**2)-r**2/(K-r**2)**2)==0
    l,s,shift=sy.symbols('l s shift')
    first,second=integral.rank_traces(chi,l,s,x,1-x,shift,G)
    for axis,trace in enumerate((first,second)):
        expected=2*chi*l*s*x**3+2*shift*x**2-2*x**3-2*j/G
        expected+=j*sy.diff(-2*lam**2,lam).subs(lam,x)/(2*G)
        if not axis:
            expected+=8*chi*l*s*x*(1-x)+4*l*l
        assert sy.expand(trace-expected)==0
    print('Ordered two-atom phase, transversality, Ward mass term and both implemented traces passed', flush=True)

def check_integrability():
    # Exact integrals of the last majorants in the large-time proof.
    a,b,h,t,z=sy.symbols('a b h t z', positive=True)
    bigger=sy.integrate(b/((1+b)**2*(1+a)**2),(a,b,sy.oo))
    assert sy.integrate(2*bigger,(b,0,sy.oo))==1
    assert sy.integrate(1/(1+a)**2,(a,1,sy.oo))==sy.Rational(1,2)
    # Small bubble radius, with b=beta H. The second estimate uses t^2<=(t+b)^2.
    assert sy.simplify(sy.integrate(t/(t+b)**3,(t,0,sy.oo))-1/(2*b))==0
    assert sy.simplify(sy.integrate(1/(t+b),(t,0,1))-sy.log(1+1/b))==0
    assert sy.integrate(-2*sy.log(t),(t,0,1))==2  # reflect the second endpoint
    assert sy.integrate(h*(1-sy.log(h)),(h,0,1))==sy.Rational(3,4)
    # z=a^nu/T0 gives the photon moment j! / a^(nu*(1+j)).
    for j in (0,1):
        assert sy.integrate(z**j*sy.exp(-z),(z,0,sy.oo))==sy.factorial(j)
    for tail in (a**(-2),(1+a*a)/a**4, a**(-4)+(1+a*a)/a**6):
        assert sy.integrate(tail,(a,1,sy.oo)).is_finite
    print('Crossed and bubble majorant integrals finite (conditional on analytic bounds)',flush=True)

def check_trace_table():
    q,T,chi,l,j,k=sy.symbols('q T chi l j k')
    R=q*p+l*a+j*g[2]+k*n
    def tr(W):
     return sy.factor(sum(eta[i,i]*sy.trace((I+p)*g[i]*W*(I-chi*T*N)*g[i]*(I+chi*T*q*N)) for i in range(4))/2)
    assert [tr(W) for W in [I,n,chi*(R*N+N*R)/2,chi*R*N*R,chi*N]] == [
        8,-4,-4*T*chi**2*q*(q+1),16*T*chi**2*q**2,0]
    assert sy.diff(tr(R),k)==-4
    x,b,M=sy.symbols('x b M')
    y=1-x
    p0=p+M*n
    W=I+y*p0+y*x*b*chi*a-chi**2*b**2*x*y*(2-3*x)*n/3
    word=sum((eta[i,i]*g[i]*W*(I-b*chi*N)*g[i]*(I+b*chi*y*N) for i in range(4)),sy.zeros(4))
    trial=4*I-2*y*p0+4*y*(3-2*x)*chi**2*b**2*n/3+4*b*y*chi*N-y*(2-x)*b*chi*(p0*N+N*p0)
    assert (trial-word).applyfunc(sy.expand)==sy.zeros(4)
    print('Off-shell inner Clifford word and outer trace table passed',flush=True)

def check_columns():
    # Compare the six implemented coefficients with the unexpanded
    # operator sandwich after D -> 1+i/d. The inner cubic E is independent.
    t,T,q,z,F,E,P=sy.symbols('t T q z F E P')
    x=z/(1+z)
    y=1-x
    d=T-t
    j=sy.I
    u=1-q
    V=u/T
    K=4*F*t**2*(3+z)/3
    kap=F*z*t**3/3
    D=1+j/d
    A=4*(1+x)
    body=8*(4+4*x*D+2*q**2*K)+(8-2*y*(1+D)+2*q**2*K)*(P-8-4*kap*q*V)
    body+=-8*j*q*K*V-4*q*K*(1-D)
    body+=t*((8-2*(2-x)*(1+D))*(-4*F*q*T*(q+1))+32*x*F*q**2*T)
    local=A*(T*P+4*j)-2*j*y*P
    cols=soft.columns(t,q,F,E,x*E,z*E,z*z*E,A,y,j)
    assert sy.cancel(sum(a*b for a,b in zip(cols,(T*P,P,1,V,T,T*T)))-d*E*body+local)==0
    print('All six finite-mass quadrature coefficients match the unsimplified sandwich',flush=True)

def check_reduction():
    # Compare BEFORE integrating d by parts. The differential operator
    # D-1 acts as -i times the d derivative, including the Gaussian.
    # d stays indeterminate, with several choices of the other ratios.
    domain,d=field("d",QQ_I)
    o=domain.one
    j=img
    def deriv(f):
        num,den=f.numer,f.denom
        return f.new(num.diff(0)*den-num*den.diff(0),den**2)
    for F0 in (0,1,2):
        for m in (1,3):
            F=o*F0
            b,w,v=o*m,o*(m+2),o*(m+1)
            h=b+w
            x=b/h
            y=w/h
            K=4*y*(3-2*x)*(b*F)**2/3
            kap=F**2*x*b**3*y**2/3
            args=(d/(m+2),b,d*(m+1)/(m+2),v,w,F,o)
            for tag,word in [('R',R),('A',A),('Z',Z)]:
                phase,U,N=word(*args)
                T=d+b*y if tag=='R' else d
                G=T+v
                q=v/G
                u=T/G
                ph=-u*T*(1+(F*q*T)**2/3)
                B=4*(-q+2*q*(3-2*u)*(F*T)**2/3)
                if tag=='R':
                    ph-=x*b+kap*q**2
                    B-=4*kap*q/G
                    core=8*(4+4*x+2*q**2*K)+(8-4*y+2*q**2*K)*B-8*j*q*K/G
                    core+=b*y*(4*x*(-4*F**2*q*T*(q+1))+32*x*F**2*q**2*T)
                    coef=32*x-2*y*B+4*q*K+8*(2-x)*b*y*F**2*q*T*(q+1)
                elif tag=='A':
                    core=16+2*B
                    coef=o*8
                else:
                    core=o*0
                    coef=8+B
                assert phase==ph and U==G*(h if tag=='R' else o)
                assert N==core+coef*deriv(ph)-j*(deriv(coef)-2*coef/G),tag
            assert X(*args)==X(args[2],b,args[0],w,v,F,o)
    print('Pre-integration-by-parts R,A,Z and crossed reflection passed on exact rational families',flush=True)

check_ordering_and_ward()
check_integrability()
check_trace_table()
check_columns()
check_reduction()

proc=subprocess.run(['/bin/sh','check_lean.sh'],cwd=base,text=True,
                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
print(proc.stdout,end='',flush=True)
assert proc.returncode==0 and 'version 4.35.0' in proc.stdout
assert 'sorryAx' not in proc.stdout and 'warning:' not in proc.stdout
for thm in ('schur_lower','interval_moment','soft_moment','halved_window','no_finite_limit'):
    assert f"'{thm}' depends on axioms: [propext, Classical.choice, Quot.sound]" in proc.stdout, thm
print('Lean 4.35.0 kernel accepted PC847.lean (5 theorems, standard axioms only)')
print('ALL VERIFICATION CHECKS PASSED')
