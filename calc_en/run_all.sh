#!/bin/sh
# Run all calculations and make the figures. Takes about 75 minutes.
set -e
cd "$(dirname "$0")"
python3 bbo.py               > out_tableS1.txt
python3 splitter.py          > out_splitter.txt
python3 filters.py           > out_filters.txt
python3 pert.py              > out_pert.txt
python3 run_hier.py          > out_table2.txt
python3 run_hier2.py         > out_hier2.txt
python3 run_scan.py L        > out_scanL.txt
python3 run_scan.py z        > out_scanz.txt
python3 pad_scan.py          > out_pads.txt
python3 accept.py            > out_accept.txt
python3 run_dist.py          > out_dist.txt
python3 run_detune.py        > out_detune.txt
python3 kappa_detuning.py    > out_kappa.txt
python3 criterion_check.py   > out_criterion.txt
python3 criterion_detune_check.py > out_criterion_detune.txt
python3 factorization_check.py > out_factorization.txt
for x in -0.5 -0.25 0 0.25 0.5; do for a in 1500 2500 3000; do python3 factorization_full_check.py $x $a 200000 81 -2.5,0,2.5; done; done > out_factorization_full.txt
python3 factorization_full_check.py 0.33 2500 200000 81 -1,0,1 >> out_factorization_full.txt
python3 factorization_full_check.py -0.33 1500 200000 81 -1,0,1 >> out_factorization_full.txt
python3 factorization_full_check.py 0.5 3000 600000 161 -2.5,0 >> out_factorization_full.txt
python3 pupil_check.py       > out_pupil.txt
python3 budget.py            > out_budget.txt
python3 event_check.py       > out_event.txt
python3 typeII_check.py      > out_typeII.txt
python3 prism_check.py       > out_prism.txt
python3 misc_checks.py       > out_misc.txt
python3 typeII_full.py       > out_typeII_full.txt   # revision: full model for type II (~20 min)
python3 mc_budget.py         > out_mc_budget.txt     # revision: Monte Carlo error budget
python3 fit_sim.py           > out_fit_sim.txt       # revision: simulated fits of N_C(a)
python3 pump_shape.py        > out_pump_shape.txt    # revision: non-Gaussian virtual pump beam
python3 defocus.py           > out_defocus.txt       # revision: axial displacement of the active areas
for f in fig2_splitter fig3_spectra fig4_aperture fig5_objective fig6_filters fig7_budget; do python3 $f.py; done
