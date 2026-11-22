#UTEN KODEMAL!!

import numpy as np
import matplotlib.pyplot as plt
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
from ast2000tools.shortcuts import SpaceMissionShortcuts
import ast2000tools.constants as const
import ast2000tools.utils as utils
import wearemovin as yargh
from orbital_inject import findtargetplanetspeed


seed = utils.get_seed('natanies')

print(seed)
mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt
t = 0.18
flight_time = 0.07
timesteps = 400000
dt = flight_time/timesteps
closest_point_str = []
shortcuts = SpaceMissionShortcuts(mission, [33759, 47759])





def launch_r (theta): #samme launch-kode som del4
    dt = 0.005
    F = 128060.01625967553 #henter launch-verdiene fra del 1
    fuel_cons = 20.09
    fuel = 11000
    R = system.radii[0]*1000/const.AU * np.array([np.cos(theta), np.sin(theta)]) #finer hvor på planeten vi er
    pos = yargh.interpolation(t)
    launch_position = np.array([pos[0][0], pos[1][0]]) #finner posisjonen for planeten iforhold til solen ved t 
    print(launch_position)
    launch_position += R    #legger til radiusen til planeten i retningen bestemt av theta
    print(launch_position)  
    mission.set_launch_parameters(F, fuel_cons, fuel, 500, launch_position, t) #setter launch-parameterene med verdier fra del1
    mission.launch_rocket(dt) 
    shortcuts = SpaceMissionShortcuts(mission, [33759])
    
    launch = shortcuts.get_launch_results()
    mission.verify_launch_result(launch[2]) #kjører ast2000tools sin launch-kode
    print(launch[0], launch[2], launch[3])
    
    return launch



def interpolate_speed(time):
    print(time)
    upper = np.searchsorted(time_r, time) #Finner nærmeste indeks til input tiden, rundet opp, som en upper bound
    lower = upper - 1 #Tar forrige indeks som lower bound 
    print(lower)
    t2, t1 = time_r[upper], time_r[lower] #Finner tidene ved indeksene til bounds 
    v1 = velocity_r[lower] #Henter hastighetene ved tidene til bounds 
    v2 = velocity_r[upper] 
    interpolatedvelocity = (v1 + (v2-v1)/(t2-t1) * (time-t1)) #Regner ut lineær interpolerte hastigheter
    return(interpolatedvelocity) #Returnerer hastighetene


    
pos = yargh.interpolation(t)
p1 = np.array([ pos[0][0], pos[1][0] ])
p2 = np.array([ pos[0][1], pos[1][1] ])
    
base_theta_offset = 0 #
theta = np.arctan((p2[1]-p1[1])/(p2[0]-p1[0])) + base_theta_offset

launch = launch_r(theta)
t = launch[1]

orient = shortcuts.get_orientation_data()
mission.verify_manual_orientation(orient[0], orient[1], orient[2])
travel = mission.begin_interplanetary_travel()
print(orient[1])

with np.load("orbits.npz") as f: 
    times_p = f["times"]
    positions_p = f["planet_positions"]

with np.load("velocitystuff.npz") as f:
    time_r = f["times"]
    positions_r = f["positions"]
    velocity_r = f["velocity"]

print(len(time_r))



#index = np.argmin(times - time)

pos_array = []
distance = []
planet_array = []
timesteps = 10000
dt = (0.226220783-t)/timesteps
totaltime = 0.226220783-t
#print(dt)
#print(t)

for i in range(timesteps): #kanskje lag en progresiv dt funksjon
    pos = travel.orient()
    delta_v = interpolate_speed(t+dt*i)-pos[2]
    travel.boost(delta_v) 
    travel.coast(dt)
    
    planet_positions = yargh.interpolation(t+i*dt)
    planet_array.append([planet_positions[0][1], planet_positions[1][1] ])
    planet_2 = np.array([planet_positions[0][1], planet_positions[1][1] ])
    pos_array.append(pos[1])
    distance.append(np.linalg.norm(pos[1]-planet_2))
    print('distance :', distance[i])

finalv = pos[2]
unitvec = -np.array([-pos[1][0]/distance[-1], pos[1][1]/distance[-1]])
stablev = np.sqrt(4*np.pi**2*system.masses[1]/distance[-1])
refv = finalv - findtargetplanetspeed(totaltime + t)
injectionmanouver = unitvec*stablev - refv

travel.boost(injectionmanouver)
travel.coast(1)
pos = travel.orient()

planet_array = np.array(planet_array)
pos_array = np.array(pos_array)

print(np.min(distance))

planet_positions = yargh.interpolation(t+totaltime+1)
planet_2 = np.array([planet_positions[0][1], planet_positions[1][1] ])
print( np.linalg.norm(pos[1]-planet_2) )

plt.plot(pos_array[:, 0], pos_array[:, 1])
plt.plot(planet_array[:, 0], planet_array[:, 0])
plt.plot(planet_array[:, 1], planet_array[:, 1])
plt.axis('square')
plt.show()








