from ast2000tools.space_mission import SpaceMission
import ast2000tools.utils as utils
import ast2000tools.constants as const
import numpy as np

seed = utils.get_seed('natanies')



mission = SpaceMission(seed)

print(mission.spacecraft_mass)
print(mission.spacecraft_area)
    
def deltav_boost_fuel(current_fuel, current_speed, delta_v):
    F = 128060.01625967553 #henter launch-verdiene fra del 1
    fuel_cons = 20.09
    
    v = np.linalg.norm(current_speed * const.AU/const.yr)
    delta_v = np.linalg.norm(delta_v * const.AU/const.yr)
    speed_boost = v + delta_v
    start_fuel = current_fuel
    current_mass = mission.spacecraft_mass + current_fuel
    dt = 10**(-6)
    time = 0
    MORE_FUEL = 0
    
    while v < speed_boost :
        
        v += (F*dt)/current_mass
        if current_fuel > 0:
            current_fuel -= fuel_cons*dt
        else:
            MORE_FUEL += fuel_cons*dt
        
        current_mass = mission.spacecraft_mass + current_fuel
        time += dt
    
    
    if current_fuel >= 0:
        print(f"time needed to achive delta_v: {time} amout of fuel needed {start_fuel - current_fuel} ")
     
    else:
        print(f"ran out of fuel. it would take {MORE_FUEL}kg of more fuel to do that manouver")
    
    spent_fuel = start_fuel-current_fuel
    
    return spent_fuel

print(deltav_boost_fuel(990, np.array([-0.99237966,  8.33219402]), np.array([-2.89306371 -0.81443867])))

