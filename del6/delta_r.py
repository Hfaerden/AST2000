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


def change_apoapsis(rmin_start, v_apoapsis, m_rocket, r_goal):
    M = system.masses[1]
    v_phi = np.array([rmin_start*np.acos(v_apoapsis[0]), rmin_start*np.asin(v_apoapsis[1])])
    
    r_ratio = rmin_start/r_goal
    
    potential_at_1 = (2*const.G * M / rmin_start)
    potential_at_2 = (2*const.G * M / r_goal)
    
    dv_sqared = v_phi**2 * (r_ratio**2 - 1) + potential_at_1 - potential_at_2 
    direction = np.sign(dv_sqared)
    dv = np.sqrt(dv_sqared)
    
    return dv, direction
    






