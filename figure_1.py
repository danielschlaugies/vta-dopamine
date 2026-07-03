import matplotlib.pyplot as plt
from brian2 import *

set_device('cpp_standalone')

from glu import generate_glu_spike_trains, spike_times_to_firing_rate

if __name__ == '__main__':
    # TODO: as of now this is not fully reproducible, might need to look up brian2 documentation
    # or set seed in glu.py explicitly
    seed(307)

    N = 50
    Tmax = 100 * second
    N_s = 0.28
    nu_glu = 4 * Hz
    interval_length = 4 * second
    window = 5 * ms

    bin_width = 50 * ms

    spikes_low, windows_low = generate_glu_spike_trains(N, 0, Tmax, nu_glu, interval_length, window)
    monitor_low = SpikeMonitor(spikes_low)

    spikes_high, windows_high = generate_glu_spike_trains(N, N_s, Tmax, nu_glu, interval_length, window)
    monitor_high = SpikeMonitor(spikes_high)

    run(100 * second)

    fig, axs = plt.subplots(nrows=2, ncols=2)

    xticks_scatter = np.array([60000, 65000, 70000])

    # low synchrony spikes scatter plot
    axs[0, 0].scatter(monitor_low.t / ms, monitor_low.i, s=10, facecolors='none', edgecolors='0.2', linewidths=0.5)

    axs[0, 0].set_xlim(60 / ms, 70 / ms)
    axs[0, 0].set_ylim(0, 50)

    axs[0, 0].set_xticks(xticks_scatter, xticks_scatter * ms)

    axs[0, 0].set_xlabel("Time (s)")
    axs[0, 0].set_ylabel("Glu unit")
    axs[0, 0].set_ylabel("Glu unit")
    axs[0, 0].set_title("Low synchrony")

    # high synchrony spikes scatter plot
    axs[0, 1].scatter(monitor_high.t / ms, monitor_high.i, s=10, facecolors='none', edgecolors='0.2', linewidths=0.5)

    axs[0, 1].set_xlim(60 / ms, 70 / ms)
    axs[0, 1].set_ylim(0, 50)

    axs[0, 1].set_xticks(xticks_scatter, xticks_scatter * ms)

    axs[0, 1].set_xlabel("Time (s)")
    axs[0, 1].set_ylabel("Glu unit")
    axs[0, 1].set_ylabel("Glu unit")
    axs[0, 1].set_title("High synchrony")

    freq_t_ticks = [0, 40, 80]
    freq_ticks = np.arange(0, 25, 5)
    freqs_low, freq_low_t = spike_times_to_firing_rate(monitor_low.t, N, bin_width)
    freqs_high, freq_high_t = spike_times_to_firing_rate(monitor_high.t, N, bin_width)

    axs[1, 0].plot(freq_low_t[:-1], freqs_low, color='black', lw=0.4)
    axs[1, 0].set_xlim(0, 100)
    axs[1, 0].set_ylim(0, 25)
    axs[1, 0].set_xticks(freq_t_ticks)
    axs[1, 0].set_yticks(freq_ticks)
    axs[1, 0].set_xlabel("Time (s)")
    axs[1, 0].set_ylabel("Glu firing rate (Hz)")

    axs[1, 1].plot(freq_high_t[:-1], freqs_high, color='black', lw=0.4)
    axs[1, 1].set_xlim(0, 100)
    axs[1, 1].set_ylim(0, 25)
    axs[1, 1].set_xticks(freq_t_ticks)
    axs[1, 1].set_yticks(freq_ticks)
    axs[1, 1].set_xlabel("Time (s)")
    axs[1, 1].set_ylabel("Glu firing rate (Hz)")

    fig.tight_layout()
    plt.show()
    fig.savefig("figure_1.png")
