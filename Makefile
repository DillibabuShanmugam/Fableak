# Description: Builds the figures and the table numbers of the FabLeak letter
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
F = paper_figures
unexport FABLEAK_ROOT

figures:
	python3 $(F)/fig3_power_layers.py
	python3 $(F)/fig4_tvla_time.py
	python3 $(F)/fig5_aes_transitions.py
	python3 $(F)/fig6_correct_key_corr.py
	python3 $(F)/fig7_measured_corr.py
	python3 $(F)/fig8_prince_transitions.py
	-cd $(F) && pdflatex -interaction=batchmode fig1_layers.tex && pdflatex -interaction=batchmode fig2_flow.tex && rm -f fig1_layers.aux fig1_layers.log fig2_flow.aux fig2_flow.log

tables:
	python3 analysis/aes_glitch_split.py
	python3 analysis/combined_units_20261010/combined_cpa_20261010.py
	python3 analysis/prince_residual_control.py

rootcause:
	cd aes_naive_sca_L1L2L3_2026-07-27/sca && python3 rootcause_aes.py

silicon:
	python3 silicon/plot_silicon.py

.PHONY: figures tables rootcause silicon
