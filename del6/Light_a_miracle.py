#UTEN KODEMAL!!

import numpy as np
import matplotlib.pyplot as plt
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
from ast2000tools.shortcuts import SpaceMissionShortcuts
import ast2000tools.constants as const
import ast2000tools.utils as utils
import wearemovin as yargh



seed = utils.get_seed('natanies')

print(seed)
mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt
t = 0.18
flight_time = 0.07
closest_point_str = []
launch_index = 0
orient_index = 1
orbit_index = 2
shortcuts = SpaceMissionShortcuts(mission, [33759, 47759, 16884])
theta = 0.65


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
    
    launch = shortcuts.get_launch_results()
    mission.verify_launch_result(launch[2]) #kjører ast2000tools sin launch-kode
    print(launch[0], launch[2], launch[3])


def put_in_orbit():
    
    pos = shortcuts.get_orientation_data()
    mission.verify_manual_orientation(pos[0], pos[1], pos[2])
    
    
    
    shortcuts.place_spacecraft_in_stable_orbit(t+flight_time, 400, 0, 1)
    spacecraft = mission.begin_landing_sequence()
    
    pos = spacecraft.orient()
    spacecraft.take_picture(filename = 'bilde_i_orbit.xml')
    
    print(pos)
    
    
p_pos = yargh.interpolation(t+ flight_time)    #henter posisjonene til planetene for tiden t
p1 = np.array([ p_pos[0][0], p_pos[1][0] ])
p2 = np.array([ p_pos[0][1], p_pos[1][1] ])

theta = np.arctan((p2[1]-p1[1])/(p2[0]-p1[0])) + theta #peker først direkte mot planet 2, så legger vi til ett offsett

launch_r(theta)
put_in_orbit()
