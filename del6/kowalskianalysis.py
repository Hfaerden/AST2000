import numpy as np
import matplotlib.pyplot as plt
from numba import njit 
import ast2000tools.constants as const

c = 3*10**8
ourmaxrelv = 10_000
k_B = const.k_B

values = np.array([632, 690, 760, 720, 820, 940, 1400, 1600, 1660, 2200, 2340, 2870])
masses = np.array([5.31 * 10**(-26)] * 3 + [2.99*10**(-15)] * 3 + [7.31*10**(-26)] * 2 + [2.66*10 **(-26)] * 2 + [4.651 * 10**(-26)] + [7.31*10**(-26)])
temperatures = np.linspace(150, 450, 300)
maxshift = values * ourmaxrelv/c
print(masses)
data = np.loadtxt("data.txt")

plt.plot(data.T[0], data.T[1])
plt.show()

sd = np.loadtxt("sigma_noise.txt")

@njit
def chisqaured(subarray, mass, sdarray):
    fluxarray = subarray.T[1]
    lam = subarray.T[0]
    bestchisquared = 1e99
    bestparam = [1.0, 1.0, 1.0]
    for lam0 in lam:
        fminlist = np.linspace(0.3, 1, 700)
        for t in temperatures:
            for fmin in fminlist:
                sigma = np.sqrt(k_B * t / mass) * lam0 / c 
                lineprofile = 1 + (fmin - 1) * np.exp(-0.5 * ((lam - lam0)/sigma)**2)
                chisquared = np.sum(((fluxarray - lineprofile)/sdarray)**2)
                if chisquared < bestchisquared:
                    bestchisquared = chisquared
                    bestparam = [t, lam0, fmin]
    return(bestparam)


for i, j in enumerate(values):
    upper = 10_000 * j / c + j
    lower = -10_000 * j / c + j
    boolean = (data[:, 0] > lower) & (data[:, 0] < upper) 
    subarray = data[boolean]
    mass = masses[i]
    sdarray = sd[boolean]
    results = chisqaured(subarray, mass, sdarray.T)
    print(results)

