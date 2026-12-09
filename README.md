Hi, I'm Drishti Sharma.

I'm worked on Type Ia supernova cosmology, focusing on how supernovae astrophysical and observational systematics affect dark energy constraints or cosmological inference. This was my master's thesis project which I extended after graduation to a publication. And this work has been published as Phys. Rev. D 114, 063544 – Published 28 September, 2026 under DOI: https://doi.org/10.1103/3dt9-qqnd .


My work involves:
- modification and extension of pre- existing codes to incorporate systematic effects
- MCMC methods and bayesian statistics
- Supernova datasets (Pantheon+, DES- Dovekie)
- Dark energy parametrizations (CPL, GEN, JBP, LOG models)

I'm particularly interested in LSST and next-generation survey cosmology. And looking into how large pool of supernovae observations would help in constraining dark energy and controlling systematics.

# Supernova Cosmology – Systematics and Dark Energy Models  

**Analysis pipeline and datasets for studying systematic effects in supernova cosmology, comparing CPL, Generalized Scale Factor, JBP, and LOG parametrizations.**

This repository contains the complete set of Python scripts (old and modified one), datasets used, and resulting plots used to investigate the impact of various systematic effects on dark energy constraints from Type Ia supernovae. The analysis compares:  

- **Chevallier–Polarski–Linder (CPL) parametrization**  
- **Generalized Scale Factor (Sinh) model**, including the transformation of \((A, B)\) parameters into \((w_0, w_a)\)  
- **Jassal–Bagla–Padmanabhan (JBP) parametrization**  
- **LOG parametrization**  

---

## 📂 Repository Contents
- **`codes.zip`** – All Python code used in this analysis:
  - Cosmological models: CPL, Generalized (Sinh), JBP, and LOG parametrizations  
  - Implementation of all systematic effects considered  
  - Transformation of \((A, B)\) to \((w_0, w_a)\)  
  - Plotting scripts for contour and parameter shift visualizations  
- **`data.zip`** – Processed SN Ia and BAO datasets used in the analysis  
- **`results.zip`** – Resulting plots and figures illustrating the impact of systematics on dark energy constraints  

---

## 🛠 Systematic Effects Modeled
- Calibration offset  
- Intergalactic dust  
- Progenitor evolution in \(x_1\) and \(M_B\)  
- Increased scatter in color correction  

---

## 🚀 Usage
1. Download and unzip the code, data, and results files  
2. Ensure Python 3.9+ with the following dependencies:
   ```bash
   pip install numpy scipy matplotlib emcee corner getdist
