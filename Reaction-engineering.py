import numpy as np
import matplotlib.pyplot as plt

# Reactor Stage
class Empirical_model():
    def __init__(self):
        self.total_cycle_time = 144
        self.reactors = 3
        self.batch_time = self.total_cycle_time/self.reactors
        self.S0 = 80 # g/L
        self.S1 = 10.8 # g/L
        self.t0 = 16 # h
        self.S_crit = 40 # g/L
        self.Temperature = 37 # g/L
        self.C_actn_1 = 4.8 # g/L
        self.C_btoh_1 = 14.2 # g/L
        self.C_etoh_1 = 2.11 # g/L
        self.Ya_s = 0.069 # g/g
        self.Yb_s = 0.205 # g/g
        self.Ye_s = 0.03 # g/g
        self.YA_s = 0.035 # g/g
        self.YB_s = 0.042 # g/g
        self.S = self.S0
        self.alpha1 = 1
        self.alpha2 = 0
        self.V = 4225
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
        L = 1.1
        k, a = (0.18117, 0.27633)
        #k, a = (0.339588, 1.805942)
        #k, a = (0.3718, 3.91026)
        n = 2
        BA = (L*(1 - np.exp(-k*t)) + a*t**(n) * np.exp(-k*t))
        return BA

    def Acetic_acid(self, t):
        L = 4.8
        k = 0.102
        n = 2
        a = 0.0343
        c = 0.5
        b = 0.4
        # tmax = 16
        AA = L * (1 - np.exp(-k * t*c)) + a * t ** (n) * np.exp(-k * (t+b))
        return AA
    def empirical_data(self):
        time = [0.0, 2.5, 12.0,14.0, 19.5, 24.0,30.0, 36.0, 42.0]
        Butanol = [0.0, 0.5, 2.6, 4.7, 10.8, 13.3, 14.0, 14.2, 13.8]
        Ethanol = [0.0, 0.1, 0.2, 0.3, 0.7, 1.0, 1.1, 1.1, 1.1]
        Acetone = [0.0, 0.2, 0.8, 1.4, 3.4, 4.5, 4.8, 4.8,4.7]
        Acetic_Acid = [0.0,0.6,3.3,4.1,4.9,5.7,4.9,5.1,5.0]
        Butyric_Acid = [0.0,0.6,5.5,5.3,2.4,1.4,1.1,1.1,1.1]
        plt.scatter(time, Butanol, color='cyan')
        plt.scatter(time,Acetone, color='blue')
        plt.scatter(time, Ethanol, color='purple')
        plt.scatter(time, Acetic_Acid, color='red')
        plt.scatter(time, Butyric_Acid, color='green')
        plt.show()
        return
    def graph(self):
        t = np.linspace(0, 48, 49)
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
        #plt.plot(t, Sugar)
        plt.axvline(self.t0, linestyle='--', color='k')
        plt.plot(t, Butanol_profile, color='cyan')
        plt.plot(t, Acetone_profile, color='blue')
        plt.plot(t, Ethanol_profile, color='purple')
        plt.plot(t, BA_profile, color='green')
        plt.plot(t, AA_profile, color='red')
        self.empirical_data()
        plt.show()


Empirical_model().graph()