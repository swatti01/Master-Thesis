# Exploring Image Cleaning Algorithms for Gamma-Ray Reconstruction with the PANOSETI Telescopes

### Master's Thesis | M.Sc. Physics (Astrophysics)

**Author:** Swatti Swatti  
**Institution:** Ruhr University Bochum, Germany  
**Supervisor:** Dr. Elisa Pueschel  
**Year:** 2026

## Research Overview

Image cleaning is an essential step in the reconstruction of atmospheric Cherenkov events, particularly for telescopes with relatively large angular pixels, such as PANOSETI.

This thesis investigates threshold-based and aperture-based image cleaning methods using simulated gamma-ray and proton-induced air showers alongside PANOSETI observational data. The analysis focuses on improving the modelling of the detector response, suppressing background noise while preserving Cherenkov signals, and investigating the influence of image cleaning on gamma-ray event reconstruction.

## Research Areas

- Detector response modelling, including pedestal fluctuations and photoelectron-to-ADU conversion.
- Threshold-based and aperture-based image cleaning.
- Cherenkov signal retention and background noise rejection.
- Hillas parameter distributions with and without night sky background (NSB).
- Influence of image cleaning on gamma/hadron image characteristics.
- Comparison of Monte Carlo simulations with observational data.
- Stereoscopic reconstruction, angular resolution and effective area.

## Repository Structure

| Directory | Description |
|---|---|
| `01_Event_Processing/` | C++/ROOT routines for processing simulated and observational data and applying image cleaning algorithms. |
| `02_Stereoscopic_Reconstruction/` | Event reconstruction routines for simulated gamma-ray and proton-induced air showers. |
| `03_Data_Analysis/` | Consolidated Jupyter notebook containing scientific analysis, statistical comparisons and resulting figures. |
| `04_Thesis/` | Master's thesis manuscript. |

## Thesis and Analysis

- [Master's Thesis (PDF)](04_Thesis/Master_thesis_Swatti_Swatti.pdf)
- [Jupyter Notebook – Analysis and Results](03_Data_Analysis/Master_Thesis_Analysis.ipynb)

The Jupyter notebook includes the saved plots and analysis outputs, allowing the results to be viewed directly without executing the code.

## Software and Computational Tools

- **Programming:** Python, C++
- **Scientific libraries:** CERN ROOT, NumPy, Pandas, SciPy, Matplotlib, Astropy
- **Analysis environment:** Jupyter Notebook
- **Computational environment:** Linux, high-performance computing (HPC), SLURM

## Data Availability

The simulation and observational datasets used in this thesis are not publicly available. The shared code facilitates reproducibility for researchers with access to the corresponding datasets.
