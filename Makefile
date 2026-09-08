MODEL_SOURCES := $(wildcard src/*.jl)

DA_INTRINSIC_PLOTS := \
	scripts/DA/da_neuron_intrinsic_voltage_ca.svg \
	scripts/DA/da_neuron_intrinsic_leak_conductance_voltage.svg

DA_CONDUCTANCE_PLOTS := \
	scripts/DA/DA_tonic_NMDA_GABA_1.svg \
	scripts/DA/DA_tonic_NMDA_GABA_2.svg

DA_PLOTS := $(DA_INTRINSIC_PLOTS) $(DA_CONDUCTANCE_PLOTS)


GABA_INTRINSIC_PLOTS := \
	scripts/GABA/gaba_neuron_single.svg \
	scripts/GABA/gaba_neuron_leak_conductance_frequency.svg

GABA_NETWORK_PLOTS := \
	scripts/GABA/gaba_coupling_spikes_comparison.svg

GABA_PLOTS := $(GABA_INTRINSIC_PLOTS) $(GABA_NETWORK_PLOTS)

MOROZOVA_LIKE_PLOTS := \
	scripts/misc/morozova_like_figure_2.png \
	scripts/misc/morozova_like_figure_12.png \


all: da_figures gaba_figures morozova_like_figures



da_figures: $(DA_PLOTS)

$(DA_INTRINSIC_PLOTS) &: scripts/DA/da_neuron_intrinsic.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/DA/da_neuron_intrinsic.jl

$(DA_CONDUCTANCE_PLOTS) &: scripts/DA/da_neuron_gaba_nmda_rect.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/DA/da_neuron_gaba_nmda_rect.jl


gaba_figures: $(GABA_PLOTS)

$(GABA_INTRINSIC_PLOTS) &: scripts/GABA/gaba_neuron_single.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/GABA/gaba_neuron_single.jl

$(GABA_NETWORK_PLOTS) &: scripts/GABA/gaba_coupling.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/GABA/gaba_coupling.jl

morozova_like_figures: $(MOROZOVA_LIKE_PLOTS)

scripts/misc/morozova_like_figure_2.png &: scripts/misc/morozova_figure_2.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. -e 'include("scripts/misc/morozova_figure_2.jl"); run(14.0, 0.14)'

scripts/misc/morozova_like_figure_12.png &: scripts/misc/morozova_figure_12.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. -e 'include("scripts/misc/morozova_figure_12.jl"); run(14.0, 0.14)'

clean:
	rm -f $(DA_PLOTS)
	rm -f $(GABA_PLOTS)

test:
	julia --project=. test/runtests.jl

.PHONY: all clean da_figures gaba_figures test
