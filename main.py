import pandas as pd
import math

# The parameters of the Goldman-Hodgkin equation are:
# - P_K: permeability of potassium ions
# - P_Na: permeability of sodium ions
# - P_Cl: permeability of chloride ions
# - [K+]_in: intracellular potassium concentration
# - [K+]_out: extracellular potassium concentration
# - [Na+]_in: intracellular sodium concentration
# - [Na+]_out: extracellular sodium concentration
# - [Cl-]_in: intracellular chloride concentration
# - [Cl-]_out: extracellular chloride concentration

#use nernst equation for cell potential calculation for ion concentrations
class Cell():
    def __init__(self,P_K, P_Na, P_Cl, K_in, K_out, Na_in, Na_out, Cl_in, Cl_out, Ca_in = None, Ca_out = None):
        self.mV = self.goldman_hodgkin_potential(P_K=P_K, P_Na=P_Na, P_Cl=P_Cl, K_in=K_in, K_out=K_out, Na_in=Na_in, Na_out=Na_out, Cl_in=Cl_in, Cl_out=Cl_out)
        self.P_K = P_K
        self.P_Na = P_Na
        self.P_Cl = P_Cl
        self.K_in = K_in
        self.K_out = K_out
        self.Na_in = Na_in
        self.Na_out = Na_out
        self.Cl_in = Cl_in
        self.Cl_out = Cl_out
        self.Ca_in = Ca_in
        self.Ca_out = Ca_out

    def goldman_hodgkin_potential(self,K_in, K_out, Na_in, Na_out, Cl_in, Cl_out,P_K=1, P_Na=1, P_Cl=1, T=310, ):
        R = 8.31446261815324  # Gas constant in J/(mol*K)
        # T is passed as an argument in Kelvins
        F = 9.64853321233100184* (10**4)  # Faraday's constant in C/mol


        return (R * T / F) * math.log((P_K * K_out + P_Na * Na_out + P_Cl * Cl_in) / (P_K * K_in + P_Na * Na_in + P_Cl * Cl_out))

