# RLWC LWP Analysis

Public R analysis project for multi-day leaf water potential measurements from two experimental sites:

- Addis Ababa
- Arba Minch

## Input

The analysis uses `Final_dataset_RRR.xlsx` with these sheets:

- `LWPaa_clean`
- `LWPamRevised1`

## Main script

See `LWP_analysis.R`.

The script:

- combines and prepares site datasets
- calculates response ratios
- produces time-response and heatmap plots
- fits mixed-effects models
- calculates emmeans and pairwise contrasts
- exports divergence summaries to Excel
