import brian2.numpy_ as np
from brian2 import *


# TODO: reproduce ValueError: some neurons of SpikeGeneratorGroup 'spikegeneratorgroup_1' spike more than once during a time step
# noinspection PyPep8Naming
@check_units(T_max=second, nu_glu=hertz, interval_mean_period=second, time_window=second)
def generate_glu_spike_trains(N_total: int, N_s: float, T_max, nu_glu, interval_mean_period,
                              time_window) -> tuple[SpikeGeneratorGroup, ndarray]:
    """
    :param N_total: int
        the total number of glutamatergic neurons
    :param N_s: float
        the fraction of synchronised neurons
    :param T_max:
        simulation time
    :param nu_glu: `Quantity`
        spike frequency of glu neurons
    :param interval_mean_period:
        mean duration of synchronous and asynchronous intervals
    :param time_window:
        time windows in which synchronised spikes occur
    :return:
    """
    N_sync = int(N_total * N_s)
    N_async = N_total - N_sync

    times = []
    ind = []

    # see https://hpaulkeeler.com/poisson-point-process-simulation/
    # for how to sample from a (homogeneous) Poisson point process
    rng = np.random.default_rng()

    # fully asynchronous share
    number_of_sampling_points_async = rng.poisson(lam=T_max * nu_glu, size=N_async)
    timepoints = int(T_max / defaultclock.dt)

    times_async = np.concatenate(
        [rng.choice(timepoints, size=n_points, replace=False) for n_points in number_of_sampling_points_async])
    times.append(times_async)

    ind_async = np.repeat(np.arange(N_sync, N_total), number_of_sampling_points_async)
    ind.append(ind_async)

    # synchronous share
    # divide simulation time into synchronous and asynchronous windows
    number_of_windows = rng.poisson(lam=T_max / interval_mean_period)
    windows = rng.choice(timepoints, size=number_of_windows, replace=False)

    # include endpoint
    if timepoints - 1 not in windows:
        windows = np.concatenate([windows, [timepoints - 1]])

    # include starting point
    if 0 not in windows:
        windows = np.concatenate([windows, [0]])
    # sort times in ascending order
    windows.sort()

    if N_sync > 0:
        starting_times = windows[:-1]
        ending_times = windows[1:]

        SYNC = rng.uniform() > 0.5
        ASYNC = not SYNC
        states = (np.arange(len(windows) - 1) % 2 == 0) == SYNC

        for t_start, t_end, mode in zip(starting_times, ending_times, states):

            if mode == ASYNC:
                number_of_sampling_points = rng.poisson(lam=(t_end - t_start) * defaultclock.dt * nu_glu, size=N_sync)

                times_epoch = np.concatenate([
                    rng.choice(t_end - t_start, size=n_points, replace=False) + t_start
                    for n_points in number_of_sampling_points
                ])
                ind_epoch = np.repeat(np.arange(0, N_sync), number_of_sampling_points)

            else:  # mode == SYNC

                number_of_sampling_points = rng.poisson(lam=(t_end - t_start) * defaultclock.dt * nu_glu)
                mastersample = rng.choice(np.arange(t_end - t_start), size=number_of_sampling_points,
                                          replace=False) + t_start

                jitters = rng.integers(low=0, high=int(time_window / defaultclock.dt),
                                       size=(N_sync, number_of_sampling_points))

                # TODO: midght need to clip here to only take values smaller t_end
                times_epoch = (mastersample + jitters).ravel()
                ind_epoch = np.repeat(np.arange(N_sync), number_of_sampling_points)

            times.append(times_epoch)
            ind.append(ind_epoch)

    return SpikeGeneratorGroup(N_total, np.concatenate(ind),
                               np.concatenate(times) * defaultclock.dt), windows * defaultclock.dt


@check_units(bin_width=second)
def spike_times_to_firing_rate(spike_times: ndarray, population_count: int, bin_width):
    """
    :param spike_times: array consisting of spike times
    :param population_count: number of glu neurons, used to calculate average firing rate
    :param bin_width: length of the time window to group spikes when calculating average (within that window) firing rate
    :return:
    """

    # TODO: maybe its better to have this as a parameter
    end = max(spike_times)
    bin_number = int(end / bin_width)
    spike_hist, bin_edges = np.histogram(spike_times, bins=bin_number)

    normalized_freq = (spike_hist / population_count) / bin_width
    return normalized_freq, bin_edges