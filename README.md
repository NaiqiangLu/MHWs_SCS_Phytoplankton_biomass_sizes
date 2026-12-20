# MHWs_SCS_Phytoplankton_biomass_sizes

## MATLAB Codes for

### Marine Heatwaves Cause Severe Reductions in Phytoplankton Biomass and Promote Community Size Miniaturization in the South China Sea Upwelling Systems

---

## Repository Overview

This repository contains the MATLAB codes used in the study:

> **Marine Heatwaves Cause Severe Reductions in Phytoplankton Biomass and Promote Community Size Miniaturization in the South China Sea Upwelling Systems**

The repository is intended to ensure the reproducibility of all analyses and figures presented in the manuscript prepared for **Journal of Geophysical Research: Oceans (JGR Oceans)**.

All MATLAB source codes are freely available under the MIT License.

---

# Repository Structure

Each folder on the `main` branch contains the MATLAB scripts for one analysis.

| Folder | Description |
|---------|-------------|
| **main** | Repository documentation, README, License, and Citation information |
| [SCS_MHWs_1982-2024_MHW_metrics_analysis](./SCS_MHWs_1982-2024_MHW_metrics_analysis/) | Detection of marine heatwaves (MHWs) and calculation of MHW metrics over the South China Sea (1982–2024) |
| [SCS_Seasonal_MHWs_Wind_field_analysis](./SCS_Seasonal_MHWs_Wind_field_analysis/) | Wind vector and wind speed analyses during seasonal marine heatwaves |
| [SCS_Seasonal_MHWs_heat-flux_analysis](./SCS_Seasonal_MHWs_heat-flux_analysis/) | Air–sea heat flux analyses, including Qnet, SSR, STR, SLHF, and SSHF |
| [SCS_Seasonal_MHWs_GPCP-precipitation_analysis](./SCS_Seasonal_MHWs_GPCP-precipitation_analysis/) | Precipitation anomaly analyses using GPCP precipitation data |
| [SCS_Seasonal_MHWs_MLD_analysis](./SCS_Seasonal_MHWs_MLD_analysis/) | Mixed layer depth (MLD) analyses during marine heatwaves |
| [SCS_Seasonal_MHWs_MLI_analysis](./SCS_Seasonal_MHWs_MLI_analysis/) | Mixed-layer irradiance (MLI) calculations and analyses |
| [SCS_Seasonal_MHWs_Chl-a_analysis](./SCS_Seasonal_MHWs_Chl-a_analysis/) | Chlorophyll-a anomaly analyses |
| [SCS_Seasonal_MHWs_BBP_Cphyto_analysis](./SCS_Seasonal_MHWs_BBP_Cphyto_analysis/) | Phytoplankton carbon biomass (Cphyto) analyses derived from BBP products |
| [SCS_Seasonal_MHWs_PFTs_analysis](./SCS_Seasonal_MHWs_PFTs_analysis/) | Phytoplankton functional type (PFT) analyses and phytoplankton size structure |

---

# Accessing the Codes

Open a folder using the links above. To download all nine folders, select **Code → Download ZIP** on the repository homepage. Run each analysis from its own folder to avoid conflicts between scripts with the same name.

---

# Software Requirements

The codes were developed and tested using:

- MATLAB R2024b

Some scripts may require the following MATLAB Toolboxes:

- Statistics and Machine Learning Toolbox
- Mapping Toolbox (optional)

---

# Data Availability

This repository contains MATLAB source codes only.

The original datasets are **not redistributed** because they are publicly available from their respective providers.

The analyses use publicly available datasets including:

- NOAA Optimum Interpolation Sea Surface Temperature (OISST)
- NOAA CPC Relative Oceanic Niño Index (RONI)
- Copernicus Marine Environment Monitoring Service (CMEMS)
- GlobColour
- Remote Sensing Systems (RSS)
- ECMWF ERA5
- CCMP Wind Analysis
- GPCP Precipitation

Please download these datasets directly from their official data providers.

---

# Reproducibility

Each folder contains the complete MATLAB scripts used to perform the corresponding analyses presented in the manuscript.

Running the scripts with the required input datasets will reproduce the results and figures reported in the study.

---

# License

This project is distributed under the **MIT License**.

---

# Citation

If you use these MATLAB codes in your research, please cite the associated publication.

The complete citation and DOI will be added after publication.

---

# Contact

**Naiqiang Lu**

College of Fisheries, Guangdong Ocean University, Zhanjiang, China

Guangdong Provincial Engineering and Technology Research Center of Far Sea Fisheries Management and Fishing of South China Sea, Zhanjiang, China

Email: **lnq13202606740@163.com**

For questions, bug reports, or suggestions, please open an Issue on GitHub or contact the corresponding author by email.
