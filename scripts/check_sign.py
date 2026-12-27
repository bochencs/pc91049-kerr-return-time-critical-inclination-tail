"""Independent rational checks of the arithmetic in SIGN."""
from fractions import Fraction as Q
from math import factorial

k = Q(14, 3)
# Polynomials in 1,p,s,p² are determined by this product grid.
for p in map(Q, [0, 1, 2]):
    for s in map(Q, [0, 1]):
        A = (1 + p - s - 4*p*p)/16
        B = (-3 + 7*p + s - 4*p*p)/16
        h = 1 - p - s
        I2 = (-2 + 3*p + s)/8 + 3*(h + 1 - 2*p)/16
        assert I2 - (1-2*p)**2/16 == A
        assert -I2 - (1-2*p)**2/16 == B
        F = I2 + (-1 + 3*p)/8 - (1-2*p)**2/32
        assert F == (-1 + 10*p - 2*s - 4*p*p)/32
        assert Q(11,24) - 5*p/4 + k*F - 2*A + s/16 - (3-k)*B - p*(7-8*p)/16 == (3*p-1)/8
for p in map(Q, [0, 1, 2, 3]):
    s = 1-p
    assert s*(1+p-s-4*p*p) + p*(-3+7*p+s-4*p*p) == 0
x = Q(3,4)
assert Q(1,5)+x*x/7+x**4/9-9*x/22 > Q(8,1000)
assert abs(2*x/7+4*x**3/9-Q(9,22)) < Q(1,100)
assert 2**11 * (Q(1,2)+(k-1)/18)**3 > 8**3
assert 4**3 * Q(4,3)**7 * (k/Q(2718,1000))**14 < 98**3
assert Q(3,4)*120 > 2**5 * (3-1)
# log 16=8 atanh(1/3).
assert 8 * sum(Q(1, (2*i+1)*3**(2*i+1)) for i in range(5)) > Q(277,100)
# Combine gamma bounds, including the pi/sqrt(pi) simplification, then raise to power six.
numerator = Q(9,10)*9*Q(22,7)/(Q(2,3)*Q(13,6))
t = 2*Q(4,3)+Q(23,6)-Q(1,8)-Q(1,46)
denominator = sum(t**j/factorial(j) for j in range(25))
assert (numerator/denominator)**6 * 2**9 * Q(4,3)**10 * Q(23,6)**20 < Q(1236,100)**6
result = k*Q(25,2)/8 + (Q(3,40)-Q(9,16))*2 + Q(180,64) + Q(35,9)*(Q(9,4)-Q(3,2)*Q(277,100)-Q(3,4))
assert result < -1
print("SIGN rational checks passed. Coefficient bound / N =", result)
