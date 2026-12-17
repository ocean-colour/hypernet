"""The wiggles effort: diagnosing and removing spectral wiggles in
WATERHYPERNET reflectance (plan: ``docs/wiggles_planning.md``; prompts:
``claude_prompts/wiggles/``).

Phase 0 scripts, run as modules from the repository root::

    python -m hypernet.wiggles.phase0a_veit          # task 5: VEIT line fits
    python -m hypernet.wiggles.phase0a_template_veit # task 3b: HSRS template SRF
    python -m hypernet.wiggles.phase0b_index         # the L1A delivery: index, split
    python -m hypernet.wiggles.phase0b_fit_all --per-scan  # SRF fits, native grids
    python -m hypernet.wiggles.l1a_vs_l2_fwhm --unweighted # L1A vs Release 2 widths
    python -m hypernet.wiggles.phase0b_stability --noise   # stability, low-sun E
    python -m hypernet.wiggles.phase0b_budget              # the H1/H2 budget
    python -m hypernet.wiggles.phase0b_calfiles --fetch    # the public cal files
    python -m hypernet.wiggles.l1a_window_pattern --refit  # the common window pattern
    python -m hypernet.wiggles.l1a_shape --refit           # E SRF shape; O2 bands
    python -m hypernet.wiggles.l1a_pwv --refit             # water vapour from E
    python -m hypernet.wiggles.phase2_wavescale --l1a      # scales, then the cal-half
    python -m hypernet.wiggles.phase2_srf_table --l1a      # table srf_table_cal.csv
    python -m hypernet.wiggles.l1a_g0_numbers              # the numbers of gate G0
    python -m hypernet.wiggles.phase3_recompute            # rho_w with each method
    python -m hypernet.wiggles.phase3_prediction           # the twin, for G3's pixels
    python -m hypernet.wiggles.phase3_metrics              # rho_w'' near and away from lines
    python -m hypernet.wiggles.phase3_features             # are real features left alone?
    python -m hypernet.wiggles.phase3_ring                 # sky line-filling in the residual?
    python -m hypernet.wiggles.phase3_panthyr              # the PANTHYR control at VEIT
    python -m hypernet.wiggles.phase3_vs_prediction        # measured against predicted
    python -m hypernet.wiggles.phase3_g3_numbers           # the numbers of gate G3
    python -m hypernet.wiggles.final_table --refit         # srf_table.csv, all clear seq.
    python -m hypernet.wiggles.final_seam                  # joining srf and linear
    python -m hypernet.wiggles.phase3_recompute --run holdout_ship   # the final snippet with
    python -m hypernet.wiggles.phase3_recompute --run final          # the cal / final table
    python -m hypernet.wiggles.final_metrics               # its metrics
    python -m hypernet.wiggles.phase2_veit_check           # the independent VEIT sample

The technical note (``reports/wiggles_technical_note.md``, L1A prompts, task 20b)::

    python -m hypernet.wiggles.note_uncertainty            # Table 5, Figure 8
    python -m hypernet.wiggles.note_figures                # all figures; Figure 6 outside the repo
    python -m hypernet.wiggles.note_check                  # its numbers and links

Committed products (small CSV tables, figures) are written next to the code,
in this directory and ``figs/phase0/``; data intermediates (parquet) go to
:data:`OUT`, outside the repository.
"""

import os

#: This directory: committed CSV tables are written here.
WIGGLES_DIR = os.path.dirname(os.path.abspath(__file__))
#: Committed Phase 0 figures.
FIGDIR = os.path.join(WIGGLES_DIR, 'figs', 'phase0')
#: The repository root (for ``docs/`` and ``hypernet/data/``).
REPO = os.path.abspath(os.path.join(WIGGLES_DIR, '..', '..'))
#: The package data directory (SRF model JSON files).
DATA_DIR = os.path.join(REPO, 'hypernet', 'data')
#: The SRF table and window pattern from Release 2 L2 (and one L1A sequence), which Phases 0-2
#: and the laboratory comparison used.  Replaced by L1A prompts task 19 (``final_table``).
TABLE_L2 = os.path.join(DATA_DIR, 'srf_table_pre_l1a.csv')
PATTERN_L2 = os.path.join(DATA_DIR, 'wavescale_window_pattern_pre_l1a.csv')
#: Phase 0 data intermediates, outside the repository.
OUT = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'phase0')
