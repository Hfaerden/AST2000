#UTEN KODEMAL!!

import numpy as np
import matplotlib.pyplot as plt
import ast2000tools
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
from ast2000tools.shortcuts import SpaceMissionShortcuts
import ast2000tools.constants as const
import ast2000tools.utils as utils
from delta_r import change_apoapsis
import wearemovin as yargh


seed = utils.get_seed('natanies')

print(seed)
mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt
t = 0.18
flight_time = 0.07
timesteps = 400000
dt = flight_time/timesteps
closest_point_str = []
shortcuts = SpaceMissionShortcuts(mission, [33759, 47759, 69919, 16884])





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


    
pos = yargh.interpolation(t)    #henter posisjonene til planetene for tiden t
p1 = np.array([ pos[0][0], pos[1][0] ])
p2 = np.array([ pos[0][1], pos[1][1] ])
    
base_theta_offset = 0.645 #henter den beste thetaverdien vi har funnet via brute force
theta = np.arctan((p2[1]-p1[1])/(p2[0]-p1[0])) + base_theta_offset #peker først direkte mot planet 2, så legger vi til ett offsett

launch = launch_r(theta) #launcher raketten
t = launch[1]


with np.load("orbits.npz") as f:  #henter planetbanene
    times_p = f["times"]
    positions_p = f["planet_positions"]




#initialiserer verdier for plotting
pos_array = []
planet_array = []




oriented = shortcuts.get_orientation_data() #bruker shortcut vi fikk for å godkjenne del4 
mission.verify_manual_orientation(oriented[0], oriented[1], oriented[2]) 
travel = mission.begin_interplanetary_travel() #starter romreisen
shortcuts.place_spacecraft_in_stable_orbit(t+flight_time, 10000, 0, 1)
pos = travel.orient()

def distance_func(r_pos, time):
    planet_positions = yargh.interpolation(time) #henter planetposisjonene
    planet_array.append([planet_positions[0][1], planet_positions[1][1] ])
    planet_2 = np.array([planet_positions[0][1], planet_positions[1][1] ])
    pos_array.append(r_pos)
    distance = (np.linalg.norm(pos[1]-planet_2)) #finner avstanden mellom planeten og raketten
    return distance


#sjekker om raketten fortsatt er i orbit etter 0.1 år
travel.coast(0.1)
pos = travel.orient()


landing = mission.begin_landing_sequence()
pos = landing.orient()
r_goal = 400+system.radii[1] #radiusen vi vil ha til slutt
pos_array = []
pos_array.append(pos[1])


dv = change_apoapsis(np.linalg.norm(pos[1]), np.linalg.norm(pos[2]), mission.spacecraft_mass, r_goal)
dir_dv = np.array([dv*(pos[2][0]/np.linalg.norm(pos[2])) , dv*(pos[2][1]/np.linalg.norm(pos[2])), 0 ])
landing.boost(dir_dv)
landing.fall(20) #sjekker banen kort tid etter oppbremsingen
pos_array.append(pos[1])

while np.linalg.norm(pos_array[-1]) < np.linalg.norm(pos_array[-2]) :
    landing.fall(10)
    pos = landing.orient()
    pos_array.append(pos[1])

v_apo = np.linalg.norm(pos[2])
distance = np.linalg.norm(pos[1])
v_needed = np.sqrt(const.G*system.masses[1]*const.m_sun/distance)
dv = v_apo-v_needed
dir_dv = np.array([dv*(pos[2][0]/np.linalg.norm(pos[2])) , dv*(pos[2][1]/np.linalg.norm(pos[2])), 0 ])
landing.boost(dv)

print( 'distance from planet after .1 years:', distance_func(pos[1], pos[0]) )

planet_positions_end = yargh.interpolation(pos[0]) #brukes for plotting


plt.plot(pos_array[:, 0], pos_array[:, 1])
plt.plot(planet_positions_end[0][0], planet_positions_end[1][0], 'o', color = 'blue')
plt.plot(planet_positions_end[0][1], planet_positions_end[1][1], 'o', color = 'blue')
plt.plot(planet_array[:, 0], planet_array[:, 1])
plt.title('rakettens faktiske bane gjennom solsystemet')
plt.axis('square')
plt.xlabel('avstand i AU')
plt.ylabel('avstand i AU')
plt.show()






