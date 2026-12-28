import sympy as S
from fractions import Fraction as F
assert __debug__
s,u,x,y,q=S.symbols('s u x y q')
def H(x):
    W=x*(1-x)
    return W*(1+(1-2*x)*(S.Rational(885,1000)+S.Rational(23889,10000)*W))
A=(s+u)/2; B=(s-u)/2; d=1-s
R=S.cancel(80000*(1-A*A-B*B-d*d+d*s*s/4-H(A)-H(B))/d)
assert S.Poly(R,u).degree()==4 and R.coeff(u,4)<0 and R.subs(u,-u).expand()==R.expand()
def positive(p,z):
    v=S.Poly(S.cancel((1+y)**3*p.subs(z,y/(1+y))),y)
    a,b,c,d=v.all_coeffs()
    assert a>0 and d>0 and ((b>0 and c*c<4*b*d) or (c>0 and b*b<4*a*c))
    print('CERTIFIED',v.as_expr())
print('CERTIFIED row remainder',R)
positive(10000*H(x)/(x*(1-x)),x)
positive(R.subs(u,0)/s,s)
positive(R.subs(u,s)/(8*s),s)
assert S.cancel(1/(1-q)-(1+24*q/25+36*q*q/25)-q*(6*q-1)**2/(25*(1-q)))==0
assert S.cancel(1/(1-q)-(1+q+24*q*q/25+36*q**3/25)-q*q*(6*q-1)**2/(25*(1-q)))==0
