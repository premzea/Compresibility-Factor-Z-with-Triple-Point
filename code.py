#%%
import thermo
import chemicals
import fluids
import matplotlib as plt
import numpy as np
from bs4 import BeautifulSoup
import requests
import lxml
import re


#%%
def getCASNumber(substance_name):
    """Retrieve the CAS number for a given substance name."""
    subs = chemicals.search_chemical(substance_name)
    return subs.CASs 

def VvdW (T: float, P, R, cas_number, Tc, Pc) -> np.complex128:
    """Van der Waals Molar Volume Solver
    Args:      
        T (float): Temperature [K]
        P (float): Pressure [Pa]
        R (float): Ideal Gas Constant [Pa m**3 / mol K]
        b (float): Van der Waals constant b [m**3/mol]
        a (float): Van der Waals constant a [Pa m**6 / mol**2]
    Returns:      
        v (np.complex128): Molar Volume roots [m**3/mol]
    """
    a = (27*R**2*Tc**2)/(64*Pc)
    b = (1*R*Tc)/(8*Pc)
    #P [Pa], T [K]
    coef = [P, -P*b - R*T, a, -a*b]
    v = np.roots(coef)
    return  v[np.isclose(v.imag, 0)][0] #[m**3/mol]


# def clapeyronP(cas_number, T1, P1, T2, Tc, Pc):     
    



#%%
def main():
    substances = ["methane", "ethane", "propane", "n-butane", "n-heptane", "ethylene", "isopentane", "carbon dioxide", "water", "ammonia", "oxygen", "nitrogen", "helium"]
    Ttr = [0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    Ptr = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15]
    R = 8.3145 # J/(mol K)
    #(me gustaria aun asi poder hacer una grafica continua, pero primero veamos solo los punticos y ya)
    #la del indice 0, va a coincidir con el indice 0 de la de las sustancias
    series = {}
    for substance in substances:
        cas_number = chemicals.search_chemical(substance).CASs
        Ttriple = chemicals.Tt(cas_number)
        Ptriple = chemicals.Pt(cas_number)
        Tc = chemicals.Tc(cas_number)  # [K]
        Pc = chemicals.Pc(cas_number)  # [Pa]
        for ttr in Ttr:
            T = ttr * Ttriple
            for ptr in Ptr:
                P = ptr * Ptriple
                Z = []
                Z = P*V / R*T #el volumen lo puedo sacar de NIST, y ya tendria todo, entonces podria calcular el Z, y asi   
                


                
            





