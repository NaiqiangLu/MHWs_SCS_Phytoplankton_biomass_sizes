# Marine heatwaves and phytoplankton in the South China Sea

MATLAB code for **Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems**

Naiqiang Lu, Yaohui Zhou, Fajin Chen, Han Tao, Pu Zhang and Chunyan Shen  
*ICES Journal of Marine Science* · Revised manuscript (R2)

This study examines changes in phytoplankton biomass and size structure during marine heatwaves (MHWs) in two upwelling systems. It focuses on summer off Vietnam (June–August) and winter off northwestern Luzon (December–February).

The regional MHW time series covers **1982–2024**. Spatial MHW statistics, phytoplankton observations and environmental comparisons cover **1998–2024**. The fixed reference period for MHW detection is **1995–2024**.

[Analysis folders](#analysis-folders) · [Running the code](#running-the-code) · [Data sources](#data-sources) · [Citation](#citation)

## Analysis folders

All ten folders are on `main`. Select a module below or choose **Code → Download ZIP** to download the repository.

| Folder | Analysis |
| --- | --- |
| [01 · Marine heatwave metrics](./01_SCS_MHWs_Metrics_Multiyear_and_Seasonal/) | Detect events and calculate frequency, mean and maximum intensity, cumulative intensity, duration and total days. |
| [02 · Chlorophyll *a*](./02_SCS_MHWs_Chl-a_Multiyear_and_Seasonal/) | Calculate daily climatologies and MHW anomalies in chlorophyll *a* (Chl-*a*). |
| [03 · Phytoplankton carbon](./03_SCS_MHWs_BBP_Cphyto_Multiyear_and_Seasonal/) | Estimate phytoplankton carbon biomass from particulate backscattering and analyse biomass anomalies. |
| [04 · Phytoplankton size structure](./04_SCS_MHWs_PFTs_Multiyear_and_Seasonal/) | Calculate changes in the fractions of pico-, nano- and microphytoplankton. |
| [05 · Mixed layer depth](./05_SCS_MHWs_MLD_Multiyear_and_Seasonal/) | Compare mixed layer depth (MLD) with its daily climatology. |
| [06 · Mixed-layer irradiance](./06_SCS_MHWs_MLI_Multiyear_and_Seasonal/) | Estimate mean irradiance in the mixed layer from surface PAR, light attenuation and MLD. |
| [07 · Wind and upwelling](./07_SCS_MHWs_Wind_Field_Multiyear_and_Seasonal/) | Calculate wind anomalies, wind stress curl and the upwelling index. |
| [08 · Air–sea heat fluxes](./08_SCS_MHWs_Heat_Flux_Multiyear_and_Seasonal/) | Analyse net surface heat flux and its shortwave, longwave, latent and sensible components. |
| [09 · Precipitation](./09_SCS_MHWs_Precipitation_Multiyear_and_Seasonal/) | Calculate rainfall climatology and anomalies during MHWs. |
| [10 · Mixed-layer heat budget](./10_SCS_MHWs_Mixed_Layer_Heat_Budget_Multiyear_and_Seasonal/) | Calculate temperature tendency, surface forcing and horizontal advection using the example routines. |

## Running the code

**The original code was developed in MATLAB R2024a/R2024b. We recommend MATLAB R2024a or later.**

| Requirement | Use |
| --- | --- |
| [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html) | **Required** for statistical analyses. |
| [M_Map (m_map)](https://www.eoas.ubc.ca/~rich/map.html) | **Required** for geographic plots. Install the package and add it to the MATLAB search path. |
| [Image Processing Toolbox](https://www.mathworks.com/products/image.html) | Additionally required for `bwconncomp` in the MHW metrics script in folder 01. |

1. Download the products for your analysis from the [data sources](#data-sources) below. Most scripts expect locally prepared MAT or NetCDF files.
2. Open one analysis folder at a time in MATLAB. Several folders contain functions with the same name. Add M_Map to your path and use `which detect -all` to check which event detector MATLAB will call.
3. Check the input paths, variable names, dimension order, dates and output folders before running a script. Prepare the daily climatologies and event masks before calculating anomalies. Scripts labelled `MHWsall` or `MHWs_all` analyse all events, while `MHWseason` scripts analyse seasonal subsets.

### Input notes

- **01 · SST.** The [metrics script](./01_SCS_MHWs_Metrics_Multiyear_and_Seasonal/MHW_detect_multiyear_1982_98-2024.m) reads `sst_Lon_Lat.mat` and annual `sst_YYYY.mat` files in longitude × latitude × day order. It reads through 2025 to support the end-of-year climatology window. The last analysis year is 2024.
- **06 · Light.** The [irradiance script](./06_SCS_MHWs_MLI_Multiyear_and_Seasonal/mixedlayer_irradiance_calculate_corrected.m) expects surface photosynthetically available radiation (PAR), the diffuse attenuation coefficient for PAR (KdPAR) and MLD. Check the KdPAR axis settings against your files. The script reads PAR and MLD in latitude × longitude × day order.
- **10 · Example data.** The [heat-budget example](./10_SCS_MHWs_Mixed_Layer_Heat_Budget_Multiyear_and_Seasonal/an_example_of_t_terms.m) describes a domain of 100–120°E, 15–40°S from July 2010 to June 2011. These are demonstration inputs, separate from the South China Sea analysis. The folder includes `Qdsw.mat`, `Qnet.mat`, `mlt.mat`, `mlu.mat`, `mlv.mat`, `pden.mat` and `sst.mat`. The surface-forcing step also loads **`mld.mat`**, which must be supplied separately on the same grid and dates. The final plotting block refers to `ttm`, `sfm` and `advm`, which the example does not define.

## Data sources

The complete research datasets must be obtained from the providers below. The links follow the manuscript’s Data Availability Statement and Supplementary Table S1. Cite the products and versions you actually use, and follow each provider’s terms.

| Variable and sampling | Data access | Dataset or method reference |
| --- | --- | --- |
| Sea surface temperature (SST), daily, 0.25° | [NOAA NCEI OISST v2.1 · AVHRR](https://www.ncei.noaa.gov/data/sea-surface-temperature-optimum-interpolation/v2.1/access/avhrr/) | [Huang et al. (2021), improvements to daily OISST v2.1](https://doi.org/10.1175/JCLI-D-20-0166.1) |
| Relative Oceanic Niño Index, 1982–2024 | [NOAA CPC · RONI](https://www.cpc.ncep.noaa.gov/products/analysis_monitoring/enso/roni/) | [L’Heureux et al. (2024), relative SST index for ENSO](https://doi.org/10.1175/JCLI-D-23-0406.1) |
| Surface currents, daily, 0.25° | NASA PO.DAAC OSCAR v2.0 · [Final](https://podaac.jpl.nasa.gov/dataset/OSCAR_L4_OC_FINAL_V2.0) · [Interim](https://podaac.jpl.nasa.gov/dataset/OSCAR_L4_OC_INTERIM_V2.0) | ESR & Dohan (2022) · [Final DOI](https://doi.org/10.5067/OSCAR-25F20) · [Interim DOI](https://doi.org/10.5067/OSCAR-25I20) |
| Chl-*a* and particulate backscattering at 443 nm, daily, 4 km | [GlobColour · merged ocean colour](https://hermes.acri.fr/index.php?class=archive) | [Maritorena & Siegel (2005), bio-optical merging](https://doi.org/10.1016/j.rse.2004.08.014) · [Maritorena et al. (2010), merged products](https://doi.org/10.1016/j.rse.2010.04.002) |
| Surface PAR and diffuse attenuation, daily, 4 km | [GlobColour · PAR and KdPAR](https://hermes.acri.fr/index.php?class=archive) | [Frouin et al. (2003), SeaWiFS PAR](https://ntrs.nasa.gov/citations/20030102166) · [Lee et al. (2005), diffuse attenuation](https://doi.org/10.1029/2004JC002275) · [Saulquin et al. (2013), KdPAR](https://doi.org/10.1016/j.rse.2012.10.002) |
| Size-specific Chl-*a*, daily, 4 km | [Copernicus Marine · OCEANCOLOUR_GLO_BGC_L3_MY_009_103](https://data.marine.copernicus.eu/product/OCEANCOLOUR_GLO_BGC_L3_MY_009_103/description) · [Product DOI](https://doi.org/10.48670/moi-00280) | [Xi et al. (2020), functional type retrieval](https://doi.org/10.1016/j.rse.2020.111704) · [Xi et al. (2021), multisensor estimates and uncertainties](https://doi.org/10.1029/2020JC017127) |
| MODIS-Aqua ocean colour for the climatological size distribution, 2003–2024 | [NASA Ocean Color · Level 3 browser](https://oceancolor.gsfc.nasa.gov/l3/) | [Waga, Hirawake & Ueno (2019), chlorophyll size distribution](https://doi.org/10.1029/2019GL085150) |
| Mixed layer depth, daily, 1/12° | [Copernicus Marine GLORYS12 · GLOBAL_MULTIYEAR_PHY_001_030](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description) · [Product DOI](https://doi.org/10.48670/moi-00021) | [Lellouche et al. (2021), GLORYS12 reanalysis](https://doi.org/10.3389/feart.2021.698876) |
| 10 m wind vectors and speed, daily analysis, 0.25° | [Remote Sensing Systems · CCMP v3.1](https://www.remss.com/measurements/ccmp/) | [Mears et al. (2022), CCMP ocean vector winds](https://doi.org/10.3390/rs14174230) |
| Surface net solar and thermal radiation, latent and sensible heat fluxes, daily, 0.25° | [ECMWF ERA5 · daily single-level statistics](https://cds.climate.copernicus.eu/datasets/derived-era5-single-levels-daily-statistics?tab=overview) | [Copernicus Climate Change Service (2024), ERA5 daily statistics](https://doi.org/10.24381/cds.4991cf48) |
| SST and sea surface winds, monthly, 0.25° | [ECMWF ERA5 · monthly means](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-monthly-means?tab=overview) | [Copernicus Climate Change Service (2019), ERA5 monthly means](https://doi.org/10.24381/cds.f17050d7) |
| Precipitation, daily, 0.5° | [GPCP v3.3 · Climate Data Store](https://doi.org/10.24381/cds.c14d9324) · [NASA GES DISC](https://disc.gsfc.nasa.gov/datasets/GPCPDAY_3.3/summary) | [Huffman et al. (2024), GPCP Level 3 daily precipitation v3.3](https://doi.org/10.5067/MEASURES/GPCP/DATA307) |

**Version and unit checks.** The manuscript links to OSCAR Final, while Table S1 cites Interim. Check the file metadata before selecting a release for replication. For ERA5, verify the accumulation interval and units before converting energy per unit area (J m⁻²) to heat flux (W m⁻²).

## Related code and methods

- **MHW detection** — [Zhao & Marin (2019), A MATLAB toolbox to detect and analyze marine heatwaves](https://doi.org/10.21105/joss.01124).
- **Chlorophyll size distribution (CSD)** — [Waga et al. (2019)](https://doi.org/10.1029/2019GL085150) describe the CSD model and its original MATLAB implementation. See also the [QAA v6 implementation](https://github.com/wendian02/QAA_v6). The study uses CSD for climatological patterns and the Copernicus size classes for MHW anomalies.
- **Mixed-layer heat budget** — [Zhang et al. (2023), Vertical structures of marine heatwaves](https://doi.org/10.1038/s41467-023-42219-0) · [Original MATLAB repository](https://github.com/scsio-ying/mhw).

## Citation

**Software.** Lu, N. *MATLAB code for Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems* [Computer software]. [GitHub](https://github.com/NaiqiangLu/MHWs_SCS_Phytoplankton_biomass_sizes). Include the commit identifier of the version used. See [CITATION.cff](./CITATION.cff) for machine-readable metadata.

**Associated manuscript.** Lu, N., Zhou, Y., Chen, F., Tao, H., Zhang, P., & Shen, C. *Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems*. Revised manuscript submitted to *ICES Journal of Marine Science* (R2).

## Funding, licence and contact

The National Natural Science Foundation of China supported this study (grants 42506037 and 42576045).

The repository code is distributed under the [MIT License](./LICENSE). External datasets and third-party software retain their respective terms.

**Naiqiang Lu** · College of Fisheries, Guangdong Ocean University, Zhanjiang, China  
Guangdong Provincial Engineering and Technology Research Center of Far Sea Fisheries Management and Fishing of South China Sea  
[lnq13202606740@163.com](mailto:lnq13202606740@163.com) · [Report a code issue](https://github.com/NaiqiangLu/MHWs_SCS_Phytoplankton_biomass_sizes/issues)
