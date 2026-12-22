"""Hamiltonian constraint of the throat data, computed from the 3-metric itself (not from Eq. (stab)):
g = N^2 ds^2 + dx^2/F + F dphi^2, N=|1+mu x|, k = -w (nu dphi + dphi nu), E,B along nu:  R3 - |k|^2 = 2 Lambda + 2 (E^2+B^2), R=1."""
import numpy as np
from fam import fam
from scipy.integrate import solve_ivp
for be,al in ((-.5,0.),(-.5,.5),(-.8,.8),(-.9,.131)):
    b,c,*_=fam(be,al); g=-be+1j*al
    G=lambda x:(g/(1+g*x)).real; dG=lambda x:-(g*g/(1+g*x)**2).real; m2=lambda x:abs(g/(1+g*x))**2; src=lambda x:abs(1-g*g)**2/abs(1-g*x)**4
    s=solve_ivp(lambda x,y:[y[1],-2*(b+c*src(x)+y[1]*G(x)+y[0]*(dG(x)+m2(x)))],(1,-1),[0,-2],rtol=1e-13,atol=1e-14,dense_output=True,method='DOP853')
    x=np.linspace(-.9,.9,181); e=1e-3; F=lambda t:s.sol(t)[0]; N=lambda t:abs(1+g*t)
    d1=lambda f:(f(x-2*e)-8*f(x-e)+8*f(x+e)-f(x+2*e))/(12*e); d2=lambda f:(-f(x+2*e)+16*f(x+e)-30*f(x)+16*f(x-e)-f(x-2*e))/(12*e*e)
    # R3 of N^2 ds^2 + (2-metric) = 2K - 2 Lap N/N, Lap N = (F N')', K = -F''/2
    R3=-d2(F)-2*(d1(F)*d1(N)+F(x)*d2(N))/N(x); w=al*F(x)/N(x)**2; print('mu=%.2f%+.3fi  Lambda R^2 %.4f  worst residual %.1e'%(g.real,g.imag,b,abs(R3-2*w*w/F(x)-2*b-2*c*src(x)).max()))
