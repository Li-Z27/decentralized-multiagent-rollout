# Decentralized Multi-Agent Rollout
Code, simulation instances, and results for "Decentralized Multi-Agent Planning under Environmental and Interaction Uncertainty".

## Requirements
- R and Packages: `igraph`, `parallel`

## Usage
All scripts use relative paths. Set the working directory to the repository root
before running any script. Simulation scripts write result files to the working
directory. The saved results used in the manuscript are provided in `Output/`.
Instance files are in `Data/`; update the `readRDS()` paths in each script (e.g.,
`readRDS("Data/G8_D_S1_environments_100.rds")`) before running.

## Folder structure
```
./
|-- README.md
|-- Data/                      Simulation instances (*_environments*.rds; 50 S1 + 50 S2
|                              per main setting; 50 instances per scaling setting)
|-- Algorithm Code/            Simulation scripts (proposed method, ablations, baselines)
|-- Output/                    Simulation results (.txt)
    |-- G8_L/  G8_D/  G16_L/  G16_D/    Proposed method, ablations, H-sensitivity
    |-- StandardMR/                     Standard multi-agent rollout baseline
    |-- PIBT/                           PIBT baseline
    |-- Sensitivity_Lambda/             Penalty sensitivity results (all three policies)
    |-- Scaling/                        Larger agent-task settings (16 x 16)
```

## Algorithm code
```
File                     Policy
Full.R                   Proposed ARA-style multi-agent rollout
Full_Level0.R            Ablation: all other agents level-0
NoAgent.R                Ablation: no agent modeling
NoUpdate.R               Ablation: no hazard updating
StandardMR.R             Baseline: standard multi-agent rollout
PIBT.R                   Baseline: PIBT
Full_Lambda.R            Penalty sensitivity (proposed method)
Full_scaling.R           Scalability experiment (proposed method)
Lambda_Sensitivity_Simulation_Settings.txt   Penalty settings (lambda_1, lambda_2, lambda_risk)
```

Each script (except `Full_Lambda.R`, see `Lambda_Sensitivity_Simulation_Settings.txt`)
contains a SIMULATION SETTINGS block describing the setting it runs as an example and 
how to run other settings: change the environment `.rds` file, sensing radius (`nei_range`), 
cluster sizes, and the output filename.

## Result-to-code mapping
```
Result                                      Simulation scripts
Planning horizon sensitivity                Full.R (H = 1-4, S2)
Ablation results                            Full.R, Full_Level0.R, NoAgent.R, NoUpdate.R
Baseline comparison                         Full.R, StandardMR.R, PIBT.R
Penalty sensitivity                         Full_Lambda.R, StandardMR.R, PIBT.R
                                            (9 penalty settings)
Computational scalability                   Full.R (G16 S2 results),
                                            Full_scaling.R (6, 8 agents)
```
