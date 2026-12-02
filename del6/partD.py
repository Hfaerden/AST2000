import numpy as np
import matplotlib.pyplot as plt
from ast2000tools.space_mission import LandingSequence, SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
import ast2000tools.constants as const
import ast2000tools.utils as utils


seed = utils.get_seed('natanies')

mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt

T = system.rotational_periods[1]


def coordinatefind(coords, time):
    r = coords[0]; theta = coords[1]; phi = coords[2]
    return([r, theta, (phi + time * 2 * np.pi/(T*const.day))%2*np.pi])



