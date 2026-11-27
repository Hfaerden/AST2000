#Uten kodemal :)
#Koden vår fra boosts.py hadde feil fortegn på aksellerasjon, som vi brukte for planen vår 
#Denne koden kjører ikke, ettersom vi ikke er i orbit, men vi mener den ville funnet de riktige paramterene dersom den blir kjørt etter å ha kommet til orbit
import numpy as np
from ast2000tools.space_mission import SpaceMission as SM
from ast2000tools.solar_system import SolarSystem as SS
import ast2000tools.utils as utils
import ast2000tools.constants as const 

seed = utils.get_seed('natanies')

mission = SM(seed)  #setter opp mission-raketten
system = SS(seed)   #setter opp solsystemet vårt

masses = system.masses #henter massene til planetene våre 
starmass = system.star_mass #henter massene til stjernen vår 

G = 4*np.pi**2
M = system.masses[1]
ourmass = 200 /const.m_sun #Massen til rakketen vår (vi er veldig tom for fuel i Del c, så ingen ekstra masse). Dette blir brukt for delen av koden som er spesifikk til del D
m = ourmass 

#Henter planetposisjonene våre fra fil og lagrer de i variabel navn
with np.load("orbits.npz") as f: 
    times = f["times"]
    positions = f["planet_positions"]

def interpolation(time):
    upper = np.searchsorted(times, time) #Finner nærmeste indeks til input tiden, rundet opp, som en upper bound
    lower = upper - 1 #Tar forrige indeks som lower bound 
    t2, t1 = times[upper], times[lower] #Finner tidene ved indeksene til bounds 
    p1 = positions[:,:,lower] #Henter posisjonene ved tidene til bounds 
    p2 = positions[:,:,upper] 
    interpolatedpositions = (p1 + (p2-p1)/(t2-t1) * (time-t1)) #Regner ut lineær interpolerte posisjoner
    return(interpolatedpositions) #Returnerer posisjonene

def findtargetplanetspeed(time):
    upper = np.searchsorted(times, time) #Finner nærmeste indeks til input tiden, rundet opp, som en upper bound
    lower = upper - 1 #Tar forrige indeks som lower bound 
    t2, t1 = times[upper], times[lower] #Finner tidene ved indeksene til bounds 
    p1 = positions[:,:,lower] #Henter posisjonene ved tidene til bounds 
    p2 = positions[:,:,upper] 
    interpolatedvelocity = (p2-p1)/(t2-t1) #Regner ut lineær interpolerte hastighet
    targetplanetinterpolatedvelocity = np.array([interpolatedvelocity[0][1], interpolatedvelocity[1][1]])
    return(targetplanetinterpolatedvelocity) #Returnerer posisjonene

#Over er likt som boosts.py fram til webemovin funksjonen


#Henter posisjon, hastighet, og tid ved orient
xstart = travel.orient()[1]
vstart = travel.orient()[2]
tstart = travel.orient()[0] 


def orbitparamfinder(pos, referencevelocity):

    r = np.linalg.norm(pos) #Regner ut avstanden
    sinfinalposrel = pos[1]/r #Regner ut cos og sin til planeten (foreshadowing for senere linjer)
    cosfinalposrel = pos[0]/r
    unitvec = -np.array([-sinfinalposrel, cosfinalposrel]) #Regner ut enhetsvektoren langs planeten for injection manouver
    #Finner verdier etter banen vår (Oppgave D1)
    print(f"distance to planet after interval = {r}") #Printer distansen til planeten (r)
    tangensialv = (np.dot(referencevelocity, unitvec)) #Regner ut tangensial hastighet  
    print(f"tangensial velocity to planet = {tangensialv}")#Printer tangensiel komponent av v 
    radialv = np.dot(referencevelocity, pos/r) #Regner ut radiell hastighet 
    print(f"radial velocity = {radialv}") #Regner ut radiell hastighet 

    #Regner ut verdier for bane (Oppgave D2)
    L = (ourmass) * r * (tangensialv)  #Regner ut spinn  
    energi = 1/2 * (ourmass) * (tangensialv**2 + radialv ** 2) - (4*np.pi**2) * (ourmass) * (system.masses[1]) / (r) #regner ut energi
    print(f"Energy at this stage: {energi}")
    
    #Regner ut apoapsis og periapsis 
    rmin = (-G * M * m + np.sqrt((G*M*m)**2 + 2 * energi * L**2 / m))/(2*energi)
    rmax = (-G * M * m - np.sqrt((G*M*m)**2 + 2 * energi * L**2 / m))/(2*energi)

    #Regner ut a, b, e, og P og skriver ut
    print(f"Apoapsis = {rmax} AU \nPeriapsis = {rmin} AU")
    a = (rmax + rmin) / 2 
    b = np.sqrt(rmax * rmin)
    print(f"Semi major axes = {a}")
    print(f"Semi minor axes = {b}")
    e = np.sqrt(1 - (b**2)/(a**2))
    print(f"Eccentricity = {e}")
    P = np.sqrt((a**3)/(m+M))
    print(f"Orbital time period P = {P}")
    return(P)

refv =  vstart - findtargetplanetspeed(tstart)
planetpos = np.array([(interpolation((tstart))[0][1]), interpolation((tstart))[1][1]]) #Regner ut relativ posisjons vektoren til planeten vi resier til
posrel = xstart - planetpos #Regener ut vår relative posisjon 
orbitaltime = orbitparamfinder(posrel, refv)

#går 10 loops gjennom for å sjekke orbital parameterene:
for i in range(10):
    travel.coast(orbitaltime) #venter mengden tid en runde skal ta 
    xnew = travel.orient()[1] #Henter posisjonen 
    vnew = travel.orient()[2] #Henter hastigheten 
    time = tstart + (i+1) * orbitaltime #oppdaterer tiden 
    refv = vstart - findtargetplanetspeed(time) #Regner ut relativ hastighet  
    planetpos = np.array([(interpolation((tstart))[0][1]), interpolation((tstart))[1][1]]) #Regner ut nye relativ posisjons vektoren til planeten 
    posrel = xnew - planetpos #Regner ut relativ posisjon 
    orbitparamfinder(posrel, vnew) #Regner ut nye verdier for banen vår rundt planeten

