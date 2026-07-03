from brian2 import *
from parameters import divolo_2019

# model a single DA neuron with only intrinsic voltages


# I_KCa uses E_k, see the mathematical models section in Morozova 2016
# k_D2 can be set to zero, see section 'The GIRK current' in the paper and its appendix S1, so that equation for I_GIRK simplifies
# TODO: g_GIRK is zero in absence of alcohol, however varies between 0 and a bit more than 0.2 mS / cm^2, see figure 3 and its value is part of model calibration
# TODO: I assume E_sNa = E_Na, validate or check this assumption
eqs = Equations('''
    dv/dt = (I_K + I_Ca + I_KCa + I_sNa + I_GIRK +  I_h + I_leak + I_Na) / c_m : volt
    
    I_K = g_K * (E_k - v) : volt
    g_K = g_bar_K / (1 + exp(- (v + 10) / 7)) : S / m^2
    
    I_Ca = g_Ca * (E_Ca - v) : volt 
    g_Ca = g_bar_Ca * alpha_c**4 / (
    
    I_KCa = g_KCa * (E_K - v) : volt 
    
    I_GIRK = g_GIRK * S_D2 * (E_K - v) : volt
    g_GIRK = P_0_g_GIRK + (P_M_g_GIRK - P_0_g_GIRK) / (1 + exp(-(EtOH - 0.4) / 0.1)) : S / m^2
    dS_D2/dt = (1 - S_D2) / (500 * ms) : # TODO unit here
    
    I_sNA = g_sNA * (E_Na - v) : volt
    I_NA = 
    
    I_sNA = 
''')

print(eqs)
#da_neuron = NeuronGroup(1, eqs, name=divolo_2019)
