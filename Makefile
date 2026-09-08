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

FIGURE_1_B := scripts/figure_1/figure_1_B.png

FIGURE_3_B := scripts/figure_3/figure_3_B.png

ETOH_PLOTS := \
	scripts/misc/etoh_sigmoid_no_xticks.svg \
	scripts/misc/etoh_sigmoid_di_Volo.svg \
	scripts/misc/etoh_sigmoid_changed_sigmoid.svg

FIGURE_6 := scripts/figure_6/figure_6_A.svg \
	scripts/figure_6/figure_6_A_sigmoid_shifted.png \
	scripts/figure_6/figure_6_A_data.csv \
	scripts/figure_6/figure_6_A_comparison.svg

SODIUM_ACTIVATION_PLOTS := \
	scripts/misc/da_sodium_activation_comparison.png \
	scripts/misc/gaba_sodium_activation_comparison.png

REPORT := report/report.pdf

all: da_figures gaba_figures morozova_like_figures figure_1_B figure_3_B etoh_figures figure_6 sodium_activation_figures report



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

figure_1_B: $(FIGURE_1_B)
$(FIGURE_1_B) &: scripts/figure_1/figure_1_B.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/figure_1/figure_1_B.jl

figure_3_B: $(FIGURE_3_B)
$(FIGURE_3_B) &: scripts/figure_3/figure_3_B.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/figure_3/figure_3_B.jl

etoh_figures: $(ETOH_PLOTS)
$(ETOH_PLOTS) &: scripts/misc/etoh_sigmoid.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/misc/etoh_sigmoid.jl

figure_6: $(FIGURE_6)

scripts/figure_6/figure_6_A_comparison.svg &: scripts/figure_6/figure_6_A.jl scripts/figure_6/figure_6_A_data.csv $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/figure_6/compare.jl

scripts/figure_6/figure_6_A_data.csv &: scripts/figure_6/figure_6_A.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. --threads auto -e 'include("scripts/figure_6/figure_6_A.jl"); plot_with_shifted_sigmoid()'

scripts/figure_6/figure_6_A_sigmoid_shifted.png &: scripts/figure_6/figure_6_A.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. --threads auto -e 'include("scripts/figure_6/figure_6_A.jl"); plot_with_shifted_sigmoid()'

scripts/figure_6/figure_6_A.svg &: scripts/figure_6/figure_6_A.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. --threads auto -e 'include("scripts/figure_6/figure_6_A.jl"); plot()'

sodium_activation_figures: $(SODIUM_ACTIVATION_PLOTS)
scripts/misc/da_sodium_activation_comparison.png &: scripts/misc/da_sodium_activation_plots.jl scripts/misc/sodium_activation_comparison.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/misc/da_sodium_activation_plots.jl

scripts/misc/gaba_sodium_activation_comparison.png &: scripts/misc/gaba_sodium_activation_plots.jl scripts/misc/sodium_activation_comparison.jl $(MODEL_SOURCES) Project.toml Manifest.toml
	julia --project=. scripts/misc/gaba_sodium_activation_plots.jl

report: $(REPORT)
$(REPORT) &: report/report.typ $(DA_PLOTS) $(GABA_PLOTS) $(MOROZOVA_LIKE_PLOTS) $(FIGURE_6)
	typst compile report/report.typ --root .

clean:
	rm -f $(DA_PLOTS)
	rm -f $(GABA_PLOTS)
	rm -f $(MOROZOVA_LIKE_PLOTS)
	rm -f $(REPORT)
	rm -f $(FIGURE_1_B)
	rm -f $(FIGURE_3_B)
	rm -f $(ETOH_PLOTS)
	rm -f $(FIGURE_6)
	rm -f $(SODIUM_ACTIVATION_PLOTS)

test:
	julia --project=. test/runtests.jl

.PHONY: all clean test report sodium_activation_figures figure_6 etoh_figures figure_3_B figure_1_B morozova_like_figures gaba_figures da_figures
