# oyster-2026
.
├── data/                                    # Raw input CSV datasets (unedited)
│   ├── Resazurin.csv                        # Plate-blanked RFU timepoints and oyster weights
│   ├── Growthrate1.csv                      # Individual average daily growth rates (ADGR)
│   └── Challenge_Va_2026.csv                # Disease challenge mortality and weight at infection
├── scripts/                                 # Numbered analysis scripts (run in order)
│   ├── 01_Resazurin.R                       # Blank correction, trapezoid AUC, Family & Cross-type LMMs
│   ├── 02_Growth.R                          # Metabolism vs. ADGR and body size correlations/LMMs
│   └── 03_Challenge.R                       # Kaplan-Meier curves, Cox PH models, and PH diagnostics
└── output/                                  # Auto-generated figures, tables, and .rds objects
    ├── figures/                             # High-resolution (600 dpi) TIFF figures
    ├── tables/                              # Formatted CSV results and Cox hazard-ratio tables
    └── rds/                                 # Intermediate cleaned/merged datasets passed between scripts
    