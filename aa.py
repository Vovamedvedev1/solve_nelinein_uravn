from sympy import symbols, zeros, diff
import sympy as sp
 
a = symbols('a')
f = sp.log(a+16.1)- 3*sp.sin(a-0.4)
 
eps = 10**(-8)
 
N_max = 500
x = zeros(N_max)
 
x[0] = 0
 
for s in range(7) :
  for n in range(N_max) :
    x[n + 1] = (x[n] - f.subs(a,x[n])/diff(f,a).subs(a,x[n])).evalf()
    if n >= 1 and abs((x[n+1]-x[n])/(1-(x[n+1]-x[n])/(x[n]-x[n-1])))<eps:
      k = n + 1
      break
  p = (1/(1 - (x[k] -x[k-1])/(x[k-1] - x[k-2]))).evalf()
  print('Найден корень x[{0}] = {1} с кратностью {2}'.format(s,x[k],p))
  f = f/pow(a - x[k],p) 