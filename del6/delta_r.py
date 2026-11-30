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





def change_apoapsis(rmin_start, rmin_end, pos, v, m_rocket, r_goal):
    M = system.masses[1]
    r_før = np.linalg.norm(pos)
    v_phi = np.array([r_før*np.acos(v[0]), r_før*np.asin(v[1])])
    
    r_ratio = r_før/r_goal
    
    potential_at_1 = (2*const.G * M / r_før)
    potential_at_2 = (2*const.G * M / r_goal)
    
    dv_sqared = v_phi**2 * (r_ratio**2 - 1) + potential_at_1 - potential_at_2 
    direction = np.sign(dv_sqared)
    dv = np.sqrt(dv_sqared)
    
    return dv, direction
    



    
    
    






