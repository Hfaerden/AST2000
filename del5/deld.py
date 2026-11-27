#Uten kodemal :)
#Koden vår fra boosts.py hadde feil fortegn på aksellerasjon, som vi brukte for planen vår 
#Her har vi fikset den koden, og satt rakketen vår der planen hadde satt oss om den hadde fungert 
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
        acomponents = [((positions[0]-x[i][0])/r) * (2*np.pi)**2 * masses/(r**2), ((positions[1]-x[i][1])/r) * (2*np.pi)**2 * masses/(r**2)]
        #Finner aksellerasjonen mot solen 
        rsun = np.sqrt(x[i][0]**2 + x[i][1]**2)
        asun = [-(x[i][0]/rsun) * (2*np.pi)**2 * starmass / (rsun**2), (-x[i][1]/rsun) * (2*np.pi)**2 * starmass / (rsun**2)]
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

#Alt over her er samme som boosts.py bortsett fra aksellerasjonslogikken som er fikset 

#Tester funksjon med verdier fra del A koden 
antallrunder = 100
print(f"orbit parameters after {antallrunder} rotations")
xstart = [0.37368712, 0.20094938]
vstart = [-3.88544337, 7.51775535]
tstart = 0.2334024074239081 
totaltime =  0.0010169 * antallrunder #periode hentet fra boosts.py, ganger med antall runder vi ta, ganger med antall runder vi tar

timesteps = 100_000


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

afterafullorbit = webemovin(tstart, xstart, vstart, timesteps, totaltime / timesteps, [], []) #Simulerer orbit med paramterene definert over 
finalfinalv = afterafullorbit[2] #Henter slutthastighet 
newnewrefv = finalfinalv - findtargetplanetspeed(totaltime + tstart) #Regner ut relativ hastighet

finalfinalposrel = afterafullorbit[1] - np.array([(interpolation((afterafullorbit[0]))[0][1]), interpolation((afterafullorbit[0]))[1][1]]) #Regner ut relativ posisjon vektor 
finalfinalposhyp = np.linalg.norm(finalfinalposrel) #Regner ut avstanden
orbitparamfinder(finalfinalposrel, newnewrefv) #Kjører parameter funksjonen med disse verdiene
