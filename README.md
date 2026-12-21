# DyAux - Dynamic Design and Optimization of Auxotrophic Communities

[![Project page](https://img.shields.io/badge/Project_page-ramanlab.github.io-ee2128)](https://ramanlab.github.io/software/dyaux/) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
This algorithm helps build auxotrophic communities and further optimize them for bioproduction

---

## Key Scripts  
- **Masterscripts for auxotrophy design and product optimisation:**
  - `AuxMasterHetero.m`  
  - `AuxMasterHomo.m`  
  - `FSEOF_dfba_masterscript.m`  
  
   Initial inputs like models and parameters (environment and kinetic) can be changed by manipulating these files.

---
- **Other scripts for analysis:**
  - `Crossfeeding.m`  
  - `runRegression.m`  
  - `globalSensitivityAnalysis.m`
    
---

## Models Used  
All models were obtained from the **BiGG Models** database. Some annotations were adjusted to ensure consistent formatting across the dataset. These annotated models can be found in models.zip

---

## Prerequisites  
- **MATLAB**
- **COBRA Toolbox**  
- **IBM ILOG CPLEX**

All simulations were conducted using **MATLAB R2018a**, **COBRA Toolbox v3.0**, and **IBM ILOG CPLEX 12.8**.

Please initialise the COBRA Toolbox and the solver before running DyAux
We recommend the ibm_cplex solver as DyAux uses *fastFVA* for efficiency.

---

## How to Use  
1. Clone the repository:  
   ```bash
   git clone https://github.com/RamanLab/DyAux.git

## Citation

DyAux does not have a paper yet. If you use it, please cite this repository (GitHub's **Cite this repository** button, top right).

## Learn more

- **Project page:** [ramanlab.github.io/software/dyaux](https://ramanlab.github.io/software/dyaux/): an overview, how others have used it, and related publications
- **Lab:** [Computational Systems Biology Lab, IIT Madras](https://ramanlab.github.io/)

## License

Released under the [MIT License](LICENSE).
