"""Check the signed first-order perturbation in the numerator, modulo z^D-1."""
import sympy as sp
z,t,A=sp.symbols('z t A', nonzero=True)
for g in range(1,11):
    d=2*g+1
    # On the unit circle, the proposed angle slope is -2 A sin(theta)/D.
    # Hence dz/dt = i z dtheta/dt = -A (z^2-1)/D.
    velocity=-A*(z*z-1)/d
    numerator=1-z**d-t*A*(z-z**(d-1))
    derivative=numerator.diff(t)+numerator.diff(z)*velocity
    assert sp.rem(sp.expand(derivative.subs(t,0)),z**d-1,z)==0
print("PASS: first-order angle displacement in genera 1 through 10")
