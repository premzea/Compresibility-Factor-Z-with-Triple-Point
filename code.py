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


def getTrange(CAS_number):
    """Retrieve the temperature range from NIST for a given CAS number."""
    url = f"https://webbook.nist.gov/cgi/fluid.cgi?TUnit=K&PUnit=MPa&DUnit=mol%2Fl&HUnit=kJ%2Fmol&WUnit=m%2Fs&VisUnit=uPa*s&STUnit=N%2Fm&Type=IsoTherm&RefState=DEF&Action=Page&ID={CAS_number}"
    response = requests.get(url).text
    soup = BeautifulSoup(response, "lxml")
    # Find the temperature range in the page
    form = soup.find("form", action="/cgi/fluid.cgi")
    li = form.find("input", {"name": "T"}).find_parent("li")
    text = li.get_text(" ", strip=True)
    print(text)
    Tmin = 0 
    Tmax = 100
    return Tmin, Tmax


#%%
def main():
    substances = ["methane", "ethane", "propane", "n-butane", "n-heptane", "ethylene", "isopentane", "carbon dioxide", "water", "ammonia", "oxygen", "nitrogen", "helium"]
    Ttr = [0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    series = []
    for substance in substances:
        cas_number = chemicals.search_chemical(substance).CASs
        Ttriple = chemicals.Tt(cas_number)
        Ptriple = chemicals.Pt(cas_number)
        #primero, revisar que T se pueden utilizar (hago una funcion de esto, o no? Eso es con beutiful soup)
        Tmin, Tmax = getTrange(cas_number)
        for ttr in Ttr:
            T = ttr * Ttriple
            NISTdataLink = f"https://webbook.nist.gov/cgi/fluid.cgi?Action=Data&Wide=on&ID={cas_number}&Type=IsoTherm&Digits=5&PLow=0.2&PHigh=100&PInc=1&T={T}&RefState=DEF&TUnit=K&PUnit=MPa&DUnit=mol%2Fl&HUnit=kJ%2Fmol&WUnit=m%2Fs&VisUnit=uPa*s&STUnit=N%2Fm"
            if Tmax > T > Tmin:
                continue
            response = requests.get(NISTdataLink).text
            soup = BeautifulSoup(response, "lxml")
            # Extract data from the table
            table = soup.find("table", {"border": "1"})
            rows = table.find_all("tr")[1:]  # Skip header row
            P = []
            V = []
            for row in rows:
                cols = row.find_all("td")
                P.append(float(cols[0].get_text()))
                V.append(float(cols[1].get_text()))
            series.append((substance, T, P, V))




