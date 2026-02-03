import numpy as np
import matplotlib.pyplot as plt

def f(x): 
    return np.log(x+16.1)-3*np.sin(x-0.4)

x = np.linspace(-16, 100, 100000)
y = f(x)

plt.plot(x, y)
plt.grid()
plt.show()