import numpy as np
import matplotlib.pyplot as plt
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
import ast2000tools.constants as const
import ast2000tools.utils as utils
from numba import jit 


def chisquared(f, ft, sigma):
    return ((f-ft)/sigma)**2

seed = utils.get_seed('natanies')

mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt

data = np.loadtxt("data.txt").T

plt.plot(data[0], data[1])
plt.show()

sd = np.loadtxt("sigma_noise.txt").T 
print(sd.shape)

temperatues = np.linspace(150, 450, 10_000)


