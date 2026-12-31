from math import cos, log, tan
p=lambda x,k: cos(x/2)**(2*k)
for k in (1,4,32):
    x=1.
    y=x+.04/k
    a=.4
    ap=a*p(x,k)/p(y,k)
    assert .39<ap<.43
    assert abs(a*p(x,k)-ap*p(y,k))<1e-13
    assert abs(log(ap/a))>=k*(y-x)*tan(.5)-1e-13
print("Two-setting ambiguity checked at three call budgets")
