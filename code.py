#%%
import chemicals
import matplotlib.pyplot as plt
import numpy as np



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
    return v[np.isclose(v.imag, 0)].real  #[m**3/mol]


def graph(series):
    # [substance] = [[Z(p1, T1), Z(p2, T1), Z(p3, T1), ..... ],[Z(p1, T2), Z(p2, T2), Z(p3, T2), ..... ],[],[],[]] = len(T)
    plt.xlabel("Reduced Pressure (P/Ptriple)")
    plt.ylabel("Compressibility Factor Z")
    # official Matplotlib marker symbols only
    shapes = ['o', 's', '^', 'v', '>', '<', 'D', '*', 'x', '+', 'p', 'h', '1']
    index = -1
    legend_elements = []
    for substance in series.keys():
        index += 1
        for ttr in series[substance].keys():
            keyList = list(series[substance][ttr].keys())
            valuesList = list(series[substance][ttr].values())
            plt.plot(keyList[0], valuesList[0], label=f"Tr={ttr}", marker=shapes[index], linestyle='None')
            # annotate each line with its reduced temperature near the last point
            if keyList[0] and valuesList[0]:
                plt.text(keyList[0][-1], valuesList[0][-1], f"Tr={ttr}", fontsize=8, ha="left", va="center")

        legend_elements.append(plt.Line2D([0], [0], marker=shapes[index], color='black', linestyle='None', label=substance))

            
    plt.legend(
        handles=legend_elements,
        title="Sustancia",
        frameon=True
    )

    plt.grid(True)
    plt.tight_layout()
    plt.show()


def solidEx(cas_number, P, T, Ttriple, Ptriple, R, Tc, Pc):
    """Check if the substance is in solid phase at given P and T
    Args:
        cas_number (str): CAS number of the substance   
        P (float): Pressure [Pa]
        T (float): Temperature [K]"""
    value = True
    hfus = chemicals.Hfus(cas_number)  # Enthalpy of fusion [J/mol] (no creo que sea, ya hubiera dado complejo)
    if P > Ptriple and T < Ttriple:
        if Ptriple*np.e**(hfus/R*(1/Ttriple - 1/T)) <= P:
            return False
    elif T <= Ttriple and P <= Ptriple: 
        #(porque la sublimacion solo pasa por debajo del triple punto)
        hvap = chemicals.phase_change.Liu(T, Tc, Pc)  # Enthalpy of vaporization [J/mol] (pero no puedo usar esta, no? No creo jajajaj)
        hsub = hvap + hfus  # Enthalpy of sublimation [J/mol]
        if Ptriple*np.e**(hsub/R*(1/Ttriple - 1/T)) <= P:
            return False
        
    return value


#%%
def main():
    # substances = ["methane", "ethane", "propane", "n-butane", "n-heptane", "ethylene", "isopentane", "carbon dioxide", "water", "ammonia", "oxygen", "nitrogen", "helium"]
    substances = ["methane"]
    # Ttr = [0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    # Ttr = [0.5, 0.7, 0.9, 1.0]
    Ttr = [1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0]
    Ptr = [0.1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15]
    R = 8.3145 # J/(mol K)
    series = {}
    for substance in substances:
        cas_number = chemicals.search_chemical(substance).CASs
        Ttriple = chemicals.Tt(cas_number) # [K]
        Ptriple = chemicals.Pt(cas_number) # [Pa]
        Tc = chemicals.Tc(cas_number)  # [K]
        Pc = chemicals.Pc(cas_number)  # [Pa]
        values = {}
        for ttr in Ttr:
            T = ttr * Ttriple
            Z = []
            PtrTuple = ()
            for ptr in Ptr:
                P = ptr * Ptriple
                if solidEx(cas_number, P, T, Ttriple, Ptriple, R, Tc, Pc):
                    V = VvdW(T, P, R, cas_number, Tc, Pc)
                    if len(V) > 1:
                        Z.append(float(P*V[0]/(R*T)))
                        Z.append(float(P*V[2]/(R*T)))
                        PtrTuple += (ptr,ptr,)
                    else:
                        Z.append(float(P*V[0]/(R*T)))
                        PtrTuple += (ptr,)
            values[ttr] = {PtrTuple: Z} #-> Este es el unico valor que va a tener, no? osea es ttr? Si porque de resto cada sustancia tiene el suyo
            #esto es dictionary nesting si. Entonces, Ptr, es la llave del Z. Pero esta
        series[substance] = values
    print(series)
    graph(series)


main()



# %%
print(chemicals.Tc(chemicals.search_chemical("methane").CASs))
print(chemicals.Tt(chemicals.search_chemical("methane").CASs))


# %%
