# Marine heatwaves and phytoplankton in the South China Sea

MATLAB code for **Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems**

Naiqiang Lu, Yaohui Zhou, Fajin Chen, Han Tao, Pu Zhang and Chunyan Shen  
Submitted to *ICES Journal of Marine Science*

We examined phytoplankton biomass and size structure during marine heatwaves (MHWs) off Vietnam in summer and northwestern Luzon in winter. Regional MHW trends cover 1982–2024. Spatial and biological analyses cover 1998–2024, with 1995–2024 as the MHW detection baseline.

## Analysis folders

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

The code was developed in **MATLAB R2024a/R2024b**. We recommend **MATLAB R2024a or later**.

- **Required** — [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html) and [M_Map (m_map)](https://www.eoas.ubc.ca/~rich/map.html).

Select **Code → Download ZIP**, extract the archive and open one analysis folder at a time in MATLAB. Add M_Map to the MATLAB path and update the file paths in the scripts before running them.

## Data sources

Download the study datasets from the providers below. The mixed-layer heat budget example in Folder 10 uses [data from the original code repository](https://github.com/scsio-ying/mhw/tree/main/data) of [Zhang et al. (2023)](https://doi.org/10.1038/s41467-023-42219-0).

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

## Related code and methods

- **MHW detection** — [Zhao & Marin (2019), A MATLAB toolbox to detect and analyze marine heatwaves](https://doi.org/10.21105/joss.01124).
- **Chlorophyll size distribution (CSD)** — [Waga et al. (2019)](https://doi.org/10.1029/2019GL085150) describe the CSD model and its original MATLAB implementation.
- **Quasi-analytical algorithm (QAA v6)** — [MATLAB implementation](https://github.com/wendian02/QAA_v6). The algorithm and its development are described in the following papers.
  - Lee et al. (2002). [Deriving inherent optical properties from water color: a multiband quasi-analytical algorithm for optically deep waters](https://doi.org/10.1364/AO.41.005755). *Applied Optics*.
  - Lee et al. (2013). [Penetration of UV-visible solar radiation in the global oceans: Insights from ocean color remote sensing](https://doi.org/10.1002/jgrc.20308). *Journal of Geophysical Research: Oceans*.
- **Mixed-layer heat budget** — [Zhang et al. (2023), Vertical structures of marine heatwaves](https://doi.org/10.1038/s41467-023-42219-0) · [Original MATLAB repository](https://github.com/scsio-ying/mhw).

## Citation

**Software.** Lu, N. *MATLAB code for Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems* [Computer software]. [GitHub](https://github.com/NaiqiangLu/MHWs_SCS_Phytoplankton_biomass_sizes). Include the commit identifier of the version used. See [CITATION.cff](./CITATION.cff) for machine-readable metadata.

**Associated manuscript.** Lu, N., Zhou, Y., Chen, F., Tao, H., Zhang, P., & Shen, C. *Marine Heatwaves Drive Phytoplankton Biomass Collapse and Community Size Miniaturization in the South China Sea Upwelling Systems*. Manuscript submitted to *ICES Journal of Marine Science*.

## Funding, licence and contact

The National Natural Science Foundation of China supported this study (grants 42506037 and 42576045).

The repository code is distributed under the [MIT License](./LICENSE). External datasets and third-party software retain their respective terms.

**Naiqiang Lu** · College of Fisheries, Guangdong Ocean University, Zhanjiang, China  
Guangdong Provincial Engineering and Technology Research Center of Far Sea Fisheries Management and Fishing of South China Sea  
[lnq13202606740@163.com](mailto:lnq13202606740@163.com) · [Report a code issue](https://github.com/NaiqiangLu/MHWs_SCS_Phytoplankton_biomass_sizes/issues)
