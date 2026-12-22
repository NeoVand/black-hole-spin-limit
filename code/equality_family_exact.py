"""Exact check of the saturating horizons without spin: mu = m real, b = c = 3(1-m^2)/(2(3+m^2)), P = m/(3+m^2)."""
import sympy as sp
x,t=sp.symbols('x t'); m=sp.symbols('m',positive=True); b=sp.Rational(3,2)*(1-m**2)/(3+m**2); c=b
src=lambda s:b+c*(1-m**2)**2/(1-m*s)**4
# [(1+mx)^2 F']' = -2 (1+mx)^2 (b+|z'|^2),  F(1)=0, F'(1)=-2
u=sp.symbols('u'); integrand=sp.expand((1+m*t)**2*b)+0
I1=sp.integrate(sp.expand((1+m*t)**2)*b,(t,1,x)); I2=c*(1-m**2)**2*sp.simplify(sp.integrate(sp.apart(sp.cancel((1+m*t)**2/(1-m*t)**4),t),t)); I2=I2.subs(t,x)-I2.subs(t,1)
Fp=sp.together((-2*(1+m)**2-2*(I1+I2))/(1+m*x)**2); Fp=sp.cancel(sp.simplify(Fp)); ap=sp.apart(sp.factor(Fp),x); F=sp.integrate(ap,x); F=sp.simplify(F-F.subs(x,1))
F=sp.factor(sp.simplify(F)); print('F =',F)
print("F(-1)",sp.simplify(F.subs(x,-1)),"F'(1)",sp.simplify(sp.diff(F,x).subs(x,1)),"F'(-1)",sp.simplify(sp.diff(F,x).subs(x,-1)))
print('equation',sp.simplify(-sp.diff(F,x,2)/2-(src(x)+sp.diff(F*m/(1+m*x),x)+F*m**2/(1+m*x)**2)))
z2=c*(1-m**2)**2/(1-m*x)**4; M1=sp.simplify(sp.integrate(sp.apart(sp.cancel(x*z2),x),(x,-1,1))/2); print('P',sp.factor(sp.simplify(M1/2)),'| (4 P)^2 - (1-b-c)(1-b/3+c) =',sp.simplify((2*M1)**2-(1-b-c)*(1-b/3+c)))
