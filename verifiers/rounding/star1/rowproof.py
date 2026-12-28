import sympy as s
u,y,d=s.symbols('u y d')
A=u+y;B=y;S=A+B;T=S+d
def H(x):
 W=x*(T-x)
 return 2*W*(T-x)*T*T+W*(T-2*x)*(-T*T/50+s.Rational(9,5)*W)
R=s.expand(100*((T*T-A*A-B*B-d*d)*T**3-H(A)-H(B)+d*S*S*T**2/4))
print(R)
print(s.factor(R.subs(u,0)))
# Complete squares for the two negative terms.
U=2*d**2*u*(d-10*y)**2+4*d**2*y*(d-5*y)**2
assert min(s.Poly(s.expand(R-U),u,y,d).coeffs())>=0
print('CERTIFIED row slack after squares',s.expand(R-U))
x=s.symbols('x')
# 2(1-x)+(1-2x)(-1/50+9x(1-x)/5) has nonnegative Bernstein-like certificate.
p=s.expand((2*(1-x)+(1-2*x)*(-s.Rational(1,50)+s.Rational(9,5)*x*(1-x))))
q=s.cancel((1+y)**3*p.subs(x,y/(1+y)))
assert min(s.Poly(q,y).coeffs())>0
print('CERTIFIED H sign',q)
