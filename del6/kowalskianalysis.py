import numpy as np
import matplotlib.pyplot as plt
from numba import njit 
import ast2000tools.constants as const

c = 3*10**8
ourmaxrelv = 10_000
k_B = const.k_B

values = np.array([632, 690, 760, 720, 820, 940, 1400, 1600, 1660, 2200, 2340, 2870]) #Bølgelengdene vi ser etter
masses = np.array([5.31 * 10**(-26)] * 3 + [2.99*10**(-26)] * 3 + [7.31*10**(-26)] * 2 + [2.66*10 **(-26)] * 2 + [4.651 * 10**(-26)] + [7.31*10**(-26)]) #Tilsvarende masser, ganget lister for å få like mange som antall bølgelengder (e.x O2 har to bølgelengder i forrige liste, så listen er ganget med to for å få to like på rad)
defaulttemperatures = np.linspace(150, 450, 301) #Temperaturene vi sjekker for å starte 
data = np.loadtxt("data.txt") #Laster inn data fra filen

plt.plot(data.T[0], data.T[1]) #Plotter dataen fra filen og viser 
plt.ylabel("Normalisert fluks")
plt.xlabel("Bølgelengde (nm)")
plt.grid()
plt.show()

sd = np.loadtxt("sigma_noise.txt") #Henter standardavvikene

@njit #njit for speedy kode 
def chisqaured(subarray, mass, sdarray, temperaturerange):
    temperatures = temperaturerange #Setter temperatur array, må gjøres her pga jit 
    fluxarray = subarray.T[1] #Initialiserer verdier for senere 
    lam = subarray.T[0] 
    bestchisquared = 1e99 
    bestparam = [1.0, 1.0, 1.0]
    for lam0 in lam: #Looper over alle sentere 
        fminlist = np.linspace(0.3, 1, 700)
        for t in temperatures: #Looper over alle temperaturer 
            for fmin in fminlist: #Looper over alle mulige fmin innenfor vidden vi sjekker 
                sigma = np.sqrt(k_B * t / mass) * lam0 / c #Regner ut standardavviken for bølgelengden 
                lineprofile = 1 + (fmin - 1) * np.exp(-0.5 * ((lam - lam0)/sigma)**2) #Regner ut linjeprofilen 
                chisquared = np.sum(((fluxarray - lineprofile)/sdarray)**2) #Regner ut chikvadrat for linjeprofilen vi sjekker 
                if chisquared < bestchisquared: #Sjekker om den er bedre enn den beste vi har funnet hittil 
                    bestchisquared = chisquared #Lagrer chikvadrat og paramterene hvis den er bedre 
                    bestparam = [t, lam0, fmin]
    return(bestparam)


for i, j in enumerate(values): #Går over alle bølgelengder med indeks og verdi 
    upper = 10_000 * j / c + j #Regner lower og upper bounds for bølgelengde med +/- 10km/s
    lower = -10_000 * j / c + j 
    boolean = (data[:, 0] > lower) & (data[:, 0] < upper) #Lager boolean liste med relevante verdier 
    subarray = data[boolean] #Henter verdiene innenfor upper og lower bound 
    mass = masses[i] #Henter massen tilsvarende bølgelengden vi ser på  
    sdarray = sd[boolean] #Henter tilsvarende standardavvik 
    results = chisqaured(subarray, mass, sdarray.T, defaulttemperatures) #Kjører chikvadrat fra maks til minste 
    if results[0] == 150: #Sjekker hvis vi har ideel temperatur under det vi sjekker og kjører på nytt mellom 50 og 150 i det tilfelle 
        print("Temperature under 150, rerunning from 50 to 150")
        temperaturesnew = np.linspace(50, 150, 101)
        results = chisqaured(subarray, mass, sdarray.T, temperaturesnew)
    if results[0] == 450: #Sjekker hvis ideele temperatur er over det vi sjekker og kjører på nytt mellom 450 og 750 i det tilfelle 
        print("Temperature over 450, rerunning from 450 to 750")
        temperaturesnew = np.linspace(450, 750, 301)
        results = chisqaured(subarray, mass, sdarray.T, temperaturesnew) #lagrer resultatene og skriver de ut 
        
    print(f"{j} nm: {results[0]} K, {results[1]} nm for center, {results[2]} Fmin")

