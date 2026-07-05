from brian2 import *

# noinspection SpellCheckingInspection
divolo_2019 = {
    'c_m': 1 * mfarad / cm2,
    'g_bar_K': 1 * mS / cm2,
    'g_bar_Ca': 2.5 * mS / cm2,
    'g_bar_KCa': 7.8 * mS / cm2,
    'g_bar_sNa': 0.13 * mS / cm2,
    # this varies between 0.13 and 0.23 for each DA neuron
    'g_l': 0.18 * mS / cm2,
    'g_bar_Na': 50 * mS / cm2,
    'g_bar_Nag': 22 * mS / cm2,
    'g_bar_kg': 7 * mS / cm2,
    'g_bar_AMPA_GABA': 0.8 * mS / cm2,
    'g_bar_NMDA_GABA': 0.5 * mS / cm2,
    'g_el': 0.02 * mS / cm2,
    'g_bar_NDMDA_DA': 18 * mS / cm2,

    'E_h': -20 * mV,
    'E_K': -90 * mV,
    'E_Ca': 50 * mV,
    'E_Na': 55 * mV,
    'E_l': -35 * mV,
    'E_lg': -51 * mV,
    'E_NMDA': 0 * mV,
    'E_AMPA': 0 * mV,
    'E_GABA': -90 * mV,

    'tau_act': 1 * ms,
    'tau_deact': 1.6 * ms,
    'tau_des': 6.1 * ms,
    'tau_desrel': 40 * ms,
    'tau_nact': 7 * ms,
    'tau_ndeact': 170 * ms,
    'tau_gact': 0.08 * ms,
    'tau_gdeact': 10 * ms,

    'P_0_g_h': 0.2 * mS / cm2,
    'P_M_g_h': 0.8 * mS / cm2,
    'P_0_g_GIRK': 0.08 * mS / cm2,
    'P_M_g_GIRK': 0.1 * mS / cm2,
    'P_0_g_AMPA_DA': 3 * mS / cm2,
    'P_M_g_AMPA_DA': 12 * mS / cm2,
    'P_0_g_GABA': 1.2 * mS / cm2,
    'P_M_g_GABA': 4.8 * mS / cm2,
}
