import sympy as sp
x,r=sp.symbols('x r'); s,b=sp.symbols('s b',real=True)
c=sp.solve(sp.Eq(s*(1-b/3+sp.Symbol('c')),1-b-sp.Symbol('c')),sp.Symbol('c'))[0]; h=1+s*x**2
F=(1-x**2)/h*(1+s-b*s/3*(1-x**2)); Y=sp.expand(sp.simplify(h*F))
print('ODE',sp.simplify(sp.diff(h*sp.diff(F,x),x)/2+(2*s*F+c*(1+s)**2)/h+b*h),'| ODE in Y',sp.simplify(h*sp.diff(Y,x,2)/2-s*x*sp.diff(Y,x)+s*Y+c*(1+s)**2+b*h**2),"| Y'''+8bsx",sp.simplify(sp.diff(Y,x,3)+8*b*s*x),"| F'(1)",sp.simplify(sp.diff(F,x).subs(x,1)))
C=sp.Symbol('C0'); g=sp.simplify((h*sp.diff(Y,x,2)/2-s*x*sp.diff(Y,x)+s*Y+C*(1+s)**2+b*h**2)-(1+s)*(s*(1-b/3+C)-(1-b-C))); print('constant lost by differentiating',g)
d=1+s-b*s/3; be=b/(3*d); Xi=1+be*s; L=3*be                     # r_+ = 1, R^2 = d
m=1-be*(2+s); e2=1-s-be*(3+s)
print('charge',sp.simplify(Xi**2*c*d-e2),'| area',sp.simplify((1+s)/Xi-d),'| Lambda R^2',sp.simplify(L*d-b),'| Eq.24',sp.simplify(F-(1+s)*(1-x**2)*(1+be*s*x**2)/((1+be*s)*h)))
print('Delta',sp.simplify((r**2+s)*(1-L*r**2/3)-2*m*r+e2-(r-1)**2*(1-be*(2+s+(1+r)**2))),'| 2a0m/(Xi^2R^2)=aH',sp.simplify(2*m/(Xi**2*d)-(1-b/3+c)))
u,v=sp.symbols('u v',real=True); f2=1+2*u*x+(u*u+v*v)*x*x; f=sp.sqrt(f2); print("ff''-v^2/f^2",sp.simplify(f*sp.diff(f,x,2)-v**2/f2))
