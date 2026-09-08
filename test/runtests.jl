import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import Random

using Test
using VTADopamine

@testset "utilities test" begin
    # test average_spike_frequency and spike_times functions
    time = [0.0, 0.24, 0.25, 0.49, 0.5, 0.74, 0.75, 0.99, 1.0] 
    voltage = [-80.0, -80.0, 0.0, -80.0, 0.0, -80.0, 0.0, -80.0, 0.0]

    avg_freq = Utils.average_spike_frequency(time, voltage, -40.0)
    @test avg_freq == 4.0
    expected_spike_times = [0.25, 0.5, 0.75, 1.0]
    spike_times = Utils.spike_times(time, voltage, -40.0)
    @test spike_times == expected_spike_times

    time = LinRange(0.0, 1.0, 100)
    voltage = -80.0 .* ones(100)
    avg_freq = Utils.average_spike_frequency(time, voltage, -40.0)
    @test avg_freq == 0.0

    # test cv_isi
    spikes = LinRange(1.0, 100.0, 100)
    cv = Utils.cv_isi(spikes)
    @test isapprox(cv, 0.0, atol=1e-8)

    # use Poisson process, should give CV of roughly 1.0
    rng = Random.Xoshiro(1234)
    spikes = Glu.poisson_point_process(100.0, 4.0; rng=rng)
    cv = Utils.cv_isi(spikes)
    @test isapprox(cv, 1.0, atol=0.1)
end

@testset "DA range as function of leak conductance" begin
    # already established that values of g_l above 0.22 do not work
    for g_l in 0.13:0.01:0.22
        v_init = -60.0
        u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
        Tmax = 10_000.0
        tspan = (0, Tmax)

        prob = DE.ODEProblem(DAIntrinsic.da_intrinsic!, u0, tspan, g_l)
        sol = DE.solve(prob)

        freq = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], -40.0)
        @test 1.0 <= freq <= 4.0
    end
end

@testset "DA response to tonic conductance applications" begin

    u0 = [-60.0, 40.0, Equations.DA.h_inf(-60.0), Equations.DA.q_inf(-60.0)]
    Tmax = 10_000.0
    tspan = (0, Tmax)

    prob = DE.ODEProblem(DAIntrinsic.da_intrinsic!, u0, tspan, 0.18)
    sol = DE.solve(prob)

    freq_intrincic = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], -40.0)
    
    function gaba_application!(du, u, p, t)
        DAIntrinsic.da_intrinsic!(du, u, p, t)
        v = du[1]
        
        du[1] += 5 * (Parameters.E_GABA - v)
    end

    prob_gaba = DE.ODEProblem(gaba_application!, u0, tspan, 0.18)
    sol_gaba = DE.solve(prob_gaba) 

    freq_gaba = Utils.average_spike_frequency(sol_gaba.t / 1000.0, sol_gaba[1, :], -40.0)

    @test freq_gaba < freq_intrincic


    function nmda_application!(du, u, p, t)
        DAIntrinsic.da_intrinsic!(du, u, p, t)
        v = u[1]
        
        du[1] += 20 * Equations.Synapses.nmda_gating(v) * (Parameters.E_NMDA - v)
    end

    prob_nmda = DE.ODEProblem(nmda_application!, u0, tspan, 0.18)
    sol_nmda = DE.solve(prob_nmda)
    freq_nmda = Utils.average_spike_frequency(sol_nmda.t / 1000.0, sol_nmda[1, :], -40.0)
    @test freq_nmda > freq_intrincic

end

@testset "GABA range as function of leak conductance" begin
    # for leak conductances between 0.025 and 0.03 mS/cm^2, the frequency is slightly below 12 Hz
    for g_lg in 0.03:0.0025:0.075
        v_init = -40.0
        u0 = [v_init, Equations.GABA.n_inf(v_init), Equations.GABA.h_inf(v_init), 0]
        Tmax = 10_000.0
        tspan = (0, Tmax)

        prob = DE.ODEProblem(GABAIntrinsic.gaba_intrinsic!, u0, tspan, g_lg)
        sol = DE.solve(prob)

        freq = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], 0.0)

        if g_lg == 0.05
            @test isapprox(freq, 17.0, atol=1.0)
        end

        @test 12.0 <= freq <= 22.0
    end
end
