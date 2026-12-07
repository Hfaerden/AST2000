import numpy as np
import matplotlib.pyplot as plt
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
import ast2000tools.constants as const
import ast2000tools.utils as utils


seed = utils.get_seed('natanies')

mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt
planetmass = system.masses[1] * const.m_sun
R = system.radii[1] * 1000
ro0 = system.atmospheric_densities[1]
m_H2 = const.m_H2
gamma = 1.4 
tplanet = 333
mu = (16.04 * 0.333 + 18.02 * 0.333 + 44.01 * 0.333)
p0 = ro0 * const.k_B * tplanet / (m_H2/2 * mu)
k = const.k_B
c1 = p0/(ro0)**gamma

g0 = const.G * planetmass / R**2

def ro(r):
    return (-g0/(c1* gamma)*(r-R)*(gamma-1) + ro0**(gamma-1))**(1/(gamma-1))

radii = np.linspace(R, R +  55_000, 100_000, dtype = float)

densities = ro(radii)

plt.plot(radii, densities)
plt.ylabel("Tetthet (kg/m^3)")
plt.xlabel("radius (m)")
plt.grid()
plt.show()

def P(roarray):
    return(c1 * roarray**gamma)

def T(Parray, roarray):
    return (Parray*mu*m_H2/2)/(k*roarray)

pressures = P(densities)

temperatures = T(pressures, densities)

plt.plot(radii, temperatures)
plt.ylabel("Temperatur (K)")
plt.xlabel("radius (m)")
plt.grid()
plt.show()

indexestoinclude = temperatures >= tplanet/2
temperaturesadiabatic = temperatures[indexestoinclude]
radiiadiabatic = radii[indexestoinclude]
plt.plot(radiiadiabatic, temperaturesadiabatic)
plt.grid()
plt.show()
print(radiiadiabatic[-1])
rhoendofadiabatic = (densities[indexestoinclude][-1])
plt.plot(radiiadiabatic, densities[indexestoinclude])
plt.show()

T_1 = 166.5 #sett inn her


r = 6024873 #henter distansen til T_0=/2
steps = 1000
mu = 26
m_H = const.m_H2/2



D = rhoendofadiabatic/np.exp(-mu*m_H*r/(const.k_B*T_1))

rho = np.exp(-mu*m_H*radii[~indexestoinclude]/(const.k_B*T_1))*D

density = list(densities[indexestoinclude]) + list(rho)

plt.plot(radii - R, density)
plt.grid()
plt.xlabel('høyde over overflaten (m)')
plt.ylabel('tetthet i kg/m^3')
plt.show()
