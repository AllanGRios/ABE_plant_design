import numpy as np
import thermodynamics as td
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# Reactor Stage
class Empirical_model():
    def __init__(self):
        self.S0 = 80 # g/L
        self.S1 = 10.8 # g/L
        self.t0 = 16 # h
        self.S_crit = 40 # g/L
        self.Temperature = 37 # g/L
        self.C_actn_1 = 4.8 # g/L
        self.C_btoh_1 = 14.2 # g/L
        self.C_etoh_1 = 1.1 # g/L
        self.Ya_s = self.C_actn_1/(self.S0-self.S1) # g/g
        self.Yb_s = self.C_btoh_1/(self.S0-self.S1) # g/g
        self.Ye_s = self.C_etoh_1/(self.S0-self.S1) # g/g
        self.S = self.S0
        self.BtOH = 0
        self.Actn = 0
        self.EtOH = 0

    def glucose(self, t):
        K = -0.3
        t0 = self.t0
        S = ((self.S0-self.S1) / (1 + np.exp(-K * (t - t0)))) + self.S1
        return S

    def butanol(self, St0, St):
        dS = St0 - St
        db = self.Yb_s*dS
        self.BtOH += db
        return

    def acetone(self, St0, St):
        dS = St0 - St
        da = self.Ya_s*dS
        self.Actn += da
        return

    def ethanol(self, St0, St):
        dS = St0 - St
        de = self.Ye_s*dS
        self.EtOH += de
        return

    def Butyric_acid(self, t):
        L = 1.0117772547639314
        k = 0.7464948260376993
        n = 9.21585017400678
        a = 3.991173527662907e-06
        BA = (L*(1 - np.exp(-k*t)) + a*t**(n) * np.exp(-k*t))
        return BA

    def Acetic_acid(self, t):
        L = 5.447106738331848
        k = 0.09423696422272063
        n = 2.5320870085695883e-06
        a = 1.2841651009247044e-09
        AA = L * (1 - np.exp(-k * t)) + a * t ** (n) * np.exp(-k * (t))
        return AA

    def empirical_data(self):
        time = [0.0, 2.5, 12.0,14.0, 19.5, 24.0,30.0, 36.0, 42.0]
        Butanol = [0.0, 0.5, 2.6, 4.7, 10.8, 13.3, 14.0, 14.2, 13.8]
        Ethanol = [0.0, 0.1, 0.2, 0.3, 0.7, 1.0, 1.1, 1.1, 1.1]
        Acetone = [0.0, 0.2, 0.8, 1.4, 3.4, 4.5, 4.8, 4.8,4.7]
        Acetic_Acid = [0.0,0.6,3.3,4.1,4.9,5.7,4.9,5.1,5.0]
        Butyric_Acid = [0.0,0.6,5.5,5.3,2.4,1.4,1.1,1.1,1.1]
        plt.scatter(time, Butanol, color='cyan', linewidth=0.1)
        plt.scatter(time,Acetone, color='blue', linewidth=0.1)
        plt.scatter(time, Ethanol, color='purple', linewidth=0.1)
        plt.scatter(time, Acetic_Acid, color='red', linewidth=0.1)
        plt.scatter(time, Butyric_Acid, color='green', linewidth=0.1)
        plt.show()
        return
    def graph(self, get_data=False):
        t = np.linspace(0, 42, 43)
        Sugar = []
        Butanol_profile = []
        Acetone_profile = []
        Ethanol_profile = []
        BA_profile = []
        AA_profile = []
        for i in t:
            S = self.glucose(i)
            S0 = self.glucose(i-1)
            Sugar.append(float(S))

            self.butanol(S0, S)
            Butanol_profile.append(self.BtOH)

            self.acetone(S0, S)
            Acetone_profile.append(self.Actn)

            self.ethanol(S0,S)
            Ethanol_profile.append(self.EtOH)

            BA = self.Butyric_acid(i)
            BA_profile.append(BA)

            AA = self.Acetic_acid(i)
            AA_profile.append(AA)

        if get_data == False:
            fig, ax = plt.subplots(figsize=(8,4), dpi=150)
            #ax.plot(t, Sugar, color='orange', linewidth=1, label='Glucose')
            ax.plot(t, Butanol_profile, color='cyan',linewidth=1, label='Butanol')
            ax.plot(t, Acetone_profile, color='blue',linewidth=1, label='Acetone')
            ax.plot(t, Ethanol_profile, color='purple',linewidth=1, label='Ethanol')
            ax.plot(t, BA_profile, color='green',linewidth=1, label='Butyric acid')
            ax.plot(t, AA_profile, color='red',linewidth=1, label='Acetic acid')
            ax.axvline(self.t0, linestyle='--', color='black',linewidth=0.5, label='Transition time')
            ax.set_xlabel('Time (h)', fontsize=12)
            ax.set_ylabel('Concentration (g/L)', fontsize=12)
            ax.set_xticks(np.arange(0, 44, 5))
            ax.set_xticks(np.arange(0, 44, 1), minor=True)
            ax.yaxis.set_major_locator(plt.MultipleLocator(10))
            ax.yaxis.set_minor_locator(plt.MultipleLocator(5))
            ax.grid(which='major', linestyle='-', linewidth=0.7, color='gray', alpha=0.55)
            ax.grid(which='minor', linestyle=':', linewidth=0.5, color='gray', alpha=0.3)
            ax.legend(loc='best', fontsize=9, frameon=True, edgecolor='gray')
            self.empirical_data()
            plt.show()
        else:
            return Sugar, Butanol_profile, Acetone_profile, Ethanol_profile, BA_profile, AA_profile

#Empirical_model().graph()

def Param_finder():
    def model(t, L, k, a, n):
        BA = (L * (1 - np.exp(-k * t)) + a * t ** (n) * np.exp(-k * t))
        return BA
    time_data = np.array([0.0, 2.5, 12.0, 14.0, 19.5, 24.0, 30.0, 36.0, 42.0])
    conc_data_BA = np.array([0.0, 0.6, 5.5, 5.3, 2.4, 1.4, 1.1, 1.1, 1.1])
    conc_data_AA = np.array([0.0,0.6,3.3,4.1,4.9,5.7,4.9,5.1,5.0])
    initial_guess = [1.1, 0.1, 0.1, 9]
    bounds_BA = ([0, 0, 0, 0], [1.2, 0.8, 0.3, 10])
    popt, pcov = curve_fit(model, time_data, conc_data_BA, p0=initial_guess, bounds=bounds_BA)
    L_fit_BA, k_fit_BA, a_fit_BA, n_fit_BA = popt
    #param_errors = np.sqrt(np.diag(pcov))
    print(L_fit_BA, k_fit_BA, a_fit_BA, n_fit_BA)
    bounds_AA = ([0,0,0,0], [np.inf, np.inf, np.inf, np.inf])
    popt_AA, pcov_AA = curve_fit(model, time_data, conc_data_AA,p0=initial_guess, bounds=bounds_AA)
    L_fit_AA, k_fit_AA, a_fit_AA, n_fit_AA = popt_AA
    print(L_fit_AA, k_fit_AA, a_fit_AA, n_fit_AA)

#Model finds how much stripping gas must be input to keep BtOH at 5 g/L
class Gas_stripping_model():
    def __init__(self):
        self.time = np.linspace(0, 42, 43)
        self.setpoint = 5 #g/L BtOH
        self.S0 = 80 # g/L
        self.S1 = 10.8 # g/L
        self.K = 0.3
        self.t0 = 16 # h
        self.C_btoh_final = 14.2  # g/L
        self.Yb_s = self.C_btoh_final/(self.S0-self.S1) # g/g
        self.C_BtOH = []
        self.V = 134168 #L broth
        self.P = 101325 #Pa
        self.T = 37 +273.15
        self.tau = np.array([[0, 1.07006452, 0.55870968, -0.18833332],
                            [-0.3886129, 0, 2.62448387, 12.23348387],
                            [-0.29303226, 1.01345161, 0, 5.34864516],
                            [4.10588728, 1.40883871, 1.59519355, 0]])

    def Concentration_curve(self, t):
        den1 = 1 + np.exp(-self.K * (t - 1 - self.t0))
        den2 = 1 + np.exp(-self.K * (t - self.t0))

        C = self.Yb_s * (self.S0 - self.S1) * ((1/den2))
        self.C_BtOH.append(float(C))
        return

    def gas_flow(self, t):
        Sc, Bc, Ac, Ec, BAc, AAc = Empirical_model().graph(get_data=True)
        nsum = 949/18.02 + Bc[t]/74.12 + Ac[t]/58.08 + Ec[t]/46.07 #mol/L = (g/L)/(g/mol)
        Bn = self.setpoint/74.12
        An = Ac[t]/58.08
        En = Ec[t]/46.07
        Wn = 949/18.02
        x = np.array([[Bn/nsum], [An/nsum], [En/nsum], [Wn/nsum]]) #in equilibrium, should assume also vap phase composition
        gamma, _ = td.NRTL(x, self.T, self.tau)

        #volumetric flow L/h
        q_numerator = (self.C_BtOH[t] * self.V)/1000 * 8.314 * self.T # C_b(t) [g/l] * V [l] * R * T
        q_denom =  74.12 * gamma[0] * x[0] * 2064.46538 # MW_b * gamma_b * x_b * Psat_b
        Q = q_numerator/q_denom # m3/s

        h1 = 9.49 #m top
        h2 = 0 # m bottom
        r0 = 0.02 # m, nozzle size
        g = 9.814
        P_atm = 101325 #Pa
        water_density = 1000 #kg/m3
        water_tension = 0.0728
        gas_density = 1.2506 # Kg/m3 N2 gas
        R0 = ((3 * r0 * water_tension) / (2 * (1000 - gas_density * 9.814)))**(1/3) #Tates Law
        R = R0 * ((P_atm + water_density * g * h1)/(P_atm + water_density * g * h2))**(1/3) #Ideal Gas Law Radius change with height
        V = (4/3) * np.pi * R**3 # bubble volume
        Qm = gamma[0] * 2064.46538 * x[0] * V * 74.12 / (8.314 * self.T) #Partial pressure of BtOH in V bubble / RT derived from n = PV/RT where P = Pi * y = gamma * psat * xi
        print(Qm, Q)

    def Start(self):
        for i in self.time:
            self.Concentration_curve(i)
            self.gas_flow(int(i))
        time = [0.0, 2.5, 12.0, 14.0, 19.5, 24.0, 30.0, 36.0, 42.0]
        Butanol = [0.0, 0.5, 2.6, 4.7, 10.8, 13.3, 14.0, 14.2, 13.8]
        plt.scatter(time, Butanol, linewidths=0.5)
        plt.plot(self.time, self.C_BtOH)
        plt.show()
        return

Gas_stripping_model().Start()



