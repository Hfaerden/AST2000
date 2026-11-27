#Uten kodemal :)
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
    interpolatedvelocity = (p2-p1)/(t2-t1) #Regner ut gjennomsnittlig hastighet
    targetplanetinterpolatedvelocity = np.array([interpolatedvelocity[0][1], interpolatedvelocity[1][1]])
    return(targetplanetinterpolatedvelocity) #Returnerer posisjonene

def webemovin(starttime, startpos, startv, timestepsN, dt, boosttime, boosts):
    #Definerer arrays for å lagre variabler
    x = np.zeros((timestepsN+1, 2))
    v = np.zeros((timestepsN+1, 2))
    a = np.zeros((timestepsN+1, 2))

    #Definerer startposisjon og hastighet i første element i arrays
    x[0] = np.array([startpos])
    v[0] = np.array([startv])

    #Finner aksellerasjon ved starten for x of y komponenter for hver planet 
    initpos = interpolation(starttime)
    r0 = np.linalg.norm(initpos)
    a0comp = [(-initpos[0]/r0) * (2*np.pi)**2 * masses/(r0**2), (-initpos[1]/r0) * (2*np.pi)**2 * masses/(r0**2)]
    a0 = [np.sum(a0comp[0]), np.sum(a0comp[1])]

    #Setter aksellerasjons startverdien i array 
    a[0] = np.array(a0)

    #definerer tidsarray
    t = np.zeros(timestepsN+1)
    t[0] = starttime

    for i in range(timestepsN):
        #Henter posisjonene ved tiden
        positions = interpolation(t[i])
        #Regner ut r vektoren fra oss til hver planet 
        r = np.sqrt((positions[0]-x[i][0])**2 + (positions[1]-x[i][1])**2)

        #Regner ut aksellerasjonen med posisjonene og r vektorer
        acomponents = [(-(positions[0]-x[i][0])/r) * (2*np.pi)**2 * masses/(r**2), -((positions[1]-x[i][1])/r) * (2*np.pi)**2 * masses/(r**2)]
        #Finner aksellerasjonen mot solen 
        rsun = np.sqrt(x[i][0]**2 + x[i][1]**2)
        asun = [(-x[i][0]/rsun) * (2*np.pi)**2 * starmass / (rsun**2), (-x[i][1]/rsun) * (2*np.pi)**2 * starmass / (rsun**2)]
        #Regner ut total aksellerasjon
        totalac = np.array([np.sum(acomponents[0]), np.sum(acomponents[1])]) + asun
        #orbitalinjection:
        if i == timestepsN -1 and boosts != []: #Tidligere bug i koden gjorde at boost logikken ikke fungerte. Da vi innså at vi kun trengte orbital injection med planen vår fikset vi buggen med en kode som kun legger til en boost ved nest siste tidssteg
            vadjust = boosts[0]
        else:
            vadjust = 0

        #Oppdaterer verdier etter hverandre
        a[i+1] = totalac
        v[i+1] = (a[i+1] * dt) + v[i] + vadjust
        x[i+1] = (v[i+1] * dt) + x[i]
        t[i+1] = t[i] + dt
    #Returnerer posisjon
    return((t[-1]), x[-1], v[-1])

#Tester funksjon med verdier fra etter launch uten noen boosts.

manualboosts = []
manualboosttimes = []
timesteps = 100_000

#Tall funnet ved bruteforcce gjennom pewpew.py for å nå planeten uten noen boosts, bortsett fra en injection manouver 
xstart = [0.1709132, -0.25603277]
vstart = [8.77556, 5.89553]
tstart = 0.18 
totaltime = 0.23342575 * 0.9999 - tstart #0.9999 med trial and error, tallene fra brute force metoden satte oss inni planeten (ikke ideelt), manuelt bianry search til vi fant en distanse som gjør injection manouver lettere, printet på linke 115, 117

#Kjører koden uten noen boosts
results =  webemovin(tstart, xstart, vstart, timesteps, totaltime/timesteps, manualboosttimes, manualboosts) #Henter resultatene med banen vår 
finalposrel = results[1] - np.array([(interpolation((results[0]))[0][1]), interpolation((results[0]))[1][1]]) #Regner ut relativ posisjon vektor 
finalposhyp = np.linalg.norm(finalposrel) #Regner ut avstanden
sinfinalposrel = finalposrel[1]/finalposhyp #Regner ut cos og sin til planeten (foreshadowing for senere linjer)
cosfinalposrel = finalposrel[0]/finalposhyp
unitvec = -np.array([-sinfinalposrel, cosfinalposrel]) #Regner ut enhetsvektoren langs planeten for injection manouver

print(f"Current distance to the planet: {np.linalg.norm(finalposrel)}") #Printer distansen til planeten
#Vi endret totaltime til denne var større enn radiusen på planeten, men mindre enn neste print

print(f"Distance required for easier orbital manouver: {np.linalg.norm(results[1]) * np.sqrt(masses[1]/(10*starmass))}") #Printer ideel distanse med formel fra Del 3

#Regner ut injection manouver for stabil bane med formellen i oppgaven, og lagrer tilsvarende boost
finalv = results[2]
stablev = np.sqrt(4*np.pi**2*masses[1]/finalposhyp)
refv = finalv - findtargetplanetspeed(totaltime + tstart)
injectionmanouver = unitvec*stablev - refv
print(f"Required injection manouver: {injectionmanouver}")
manualboosttimes = [totaltime]
manualboosts = [injectionmanouver]

#Kjører banen på nytt med regnet ut injection manouver
newresults = webemovin(tstart, xstart, vstart, timesteps, totaltime/timesteps, manualboosttimes, manualboosts)
finalv = newresults[2]
finalposrel = newresults[1] - np.array([(interpolation((newresults[0]))[0][1]), interpolation((newresults[0]))[1][1]]) #Regner ut relativ posisjons vektor 
finalposhyp = np.linalg.norm(finalposrel) #Regner ut avstanden
newrefv = finalv - findtargetplanetspeed(totaltime + tstart) #Regner ut relativ hastighet til planeten
#Printer ut nyttig data
print(f"Velocity at end without injection manouver: {results[2]}")
print(f"Velocity at end with injection manouver {finalv} in reference to sun \n")
print(f"new results: {newresults}")

print("Følgende gir oss paramterene for orbiten vår rett etter injectionmanouver, altså for del D. deld.py simulerer dette i lengere tid for flere runder.")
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

#Kjører funksjonen med resultatene våre fra koden med injectionmanouver 
orbitparamfinder(finalposrel, newrefv)
