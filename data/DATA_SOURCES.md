# Data sources

All raw files are in `data/raw/`. Downloaded 2026-11-28 unless noted.

| folder / file | what | source | period | licence / citation |
|---|---|---|---|---|
| `firms/fire_archive_SV-C2_857064.csv` | VIIRS S-NPP 375 m active-fire hotspots, Indonesia, standard (quality-controlled) product | NASA FIRMS archive download, request 857064 (downloaded by the team, 2026-11-27) | 2012-01-20 .. 2026-08-31 | NASA open data; cite FIRMS (DOI 10.5067/FIRMS/VIIRS/VNP14IMGT_NRT.002) |
| `firms/fire_nrt_SV-C2_857064.csv` | same sensor, near-real-time product (no `type` column) | same request | 2026-09-01 .. 2026-11-01 | as above |
| `chirps_v3_p25/chirps_v3_rnl_p25_daily_sumatra_kalimantan.nc` | daily rainfall (mm/day), 0.25 deg, cropped to lon 94.5-119.5, lat -6.5-6.5 | CHIRPS v3.0 daily "rnl" (ERA5-disaggregated) https://data.chc.ucsb.edu/products/CHIRPS/v3.0/daily/final/rnl/p25/ | 2011-08-01 .. 2026-10-31 | public domain; cite Funk et al. 2015 (Sci. Data 2:150066) and CHIRPS v3 |
| `peat/GPM2022_GMC/` | Global Peatland Map 2.0, ~1 km, 1 = peat dominated, 2 = peat in soil mosaic | Greifswald Mire Centre / UNEP Global Peatlands Assessment 2022 (downloaded by the team) | static | see `GPM2022_Licence.txt` |
| `climate_indices/nino34_weekly_cpc_oisst.txt` | weekly Nino 3.4 SST anomaly (OISST v2.1), weeks centred on Wednesday | https://www.cpc.ncep.noaa.gov/data/indices/wksst9120.for | 1981 .. 2026-11-18 | NOAA, public domain |
| `climate_indices/dmi_weekly_noaa_osmc_oisst.nc` | weekly Dipole Mode Index (IOD), OISST based, weeks stamped on Sunday | https://stateoftheocean.osmc.noaa.gov/sur/data/dmi.nc | 1981 .. 2026-09-27 | NOAA, public domain |
| `climate_indices/nino34_monthly_psl_anom.txt` | monthly Nino 3.4 anomaly (reference only) | https://psl.noaa.gov/data/correlation/nina34.anom.data | 1948 .. 2026-10 | NOAA PSL |
| `climate_indices/oni_cpc.txt` | Oceanic Nino Index, 3-month running (reference only) | https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt | 1950 .. ASO 2026 | NOAA CPC |
| `climate_indices/dmi_monthly_psl_hadisst.txt` | monthly DMI, HadISST (reference only; ends May 2026) | https://psl.noaa.gov/gcos_wgsp/Timeseries/Data/dmi.had.long.data | 1870 .. 2026-05 | NOAA PSL |
| `climate_indices/nino34_monthly_cpc_ersst5.txt` | monthly Nino 3.4 (ERSST v5, 1991-2020 base), CPC indices folder (reference only; ends Jun 2026) | https://www.cpc.ncep.noaa.gov/data/indices/ersst5.nino.mth.91-20.ascii | 1950 .. 2026-06 | NOAA CPC |
| `climate_indices/dmi_monthly_cpc_ersst.txt` | monthly DMI (ERSST v6; columns WTIO, SETIO, DMI), CPC (reference only; ends Aug 2026; recent months may still be revised) | https://www.cpc.ncep.noaa.gov/products/international/ocean_monitoring/IODMI/mnth.ersstv6.clim19912020.dmi_current.txt | 1950s .. 2026-08 | NOAA CPC |
| `boundaries/geoBoundaries-IDN-ADM1.geojson` | Indonesian provinces (34) | geoBoundaries gbOpen IDN ADM1 | current | CC BY 4.0; cite Runfola et al. 2020 |

## Things to know (and mention in the report)

1. **Peat map differs from the plan.** The progress report cites the BBSDLP *Peta Lahan Gambut*
   (ref [18]). We used the **Global Peatland Map 2.0** instead because it is openly downloadable and
   includes the Indonesian national peat data. Update reference [18] in the final report.
2. **CHIRPS v3, not v2.** CHC has removed the v2.0 0.25 deg daily files. v3.0 is the current
   version. Its daily values are CHIRPS *pentad* totals split into days using ERA5 timing (the "rnl"
   variant). Weekly and monthly sums are reliable. Day-level timing, which feeds `consec_dry_days`,
   is approximate.
3. **Grid = CHIRPS 0.25 deg pixels** (~28 x 28 km, ~770 km2), not 25 x 25 km, so rainfall needs no
   resampling. The report allows this ("cell size may be adjusted to match the resolution of the
   rainfall product"). The result is 1,497 cells (cells with >= 10 % Indonesian Sumatra/Kalimantan land).
4. **Hotspot cleaning.**
   - Archive rows with `type != 0` (volcano, static industrial source, offshore) were removed.
   - NRT rows have no `type`, so NRT points within ~1 km of those static sources were removed.
   - Only points on Indonesian Sumatra/Kalimantan land (2 km coastal buffer) were kept.
   - The target counts nominal + high confidence only; `low` was dropped (4 % of points).
   - Dates were converted from UTC to local solar time, so night overpasses fall on the right day.
5. **Archive vs NRT.** From Sep 2026 the labels come from the NRT product. It is the same sensor and
   algorithm but not yet quality-controlled. Only the last ~8 test weeks are affected.
6. **DMI ends 2026-09-27.** Later weeks carry the last value forward. `dmi_age_days` records how
   stale it is.
7. **Why not CHIRPS on NOAA ERDDAP or Open-Meteo?** ERDDAP `chirps20GlobalDailyP05` (v2.0) ends
   2026-06-30, so it misses the Jul-Oct 2026 test season. Open-Meteo's free limit (10 k calls/day)
   is too small for 1,497 cells x 15 years.
8. **Why weekly Nino 3.4 / DMI as the main features?** The monthly CPC files end Jun 2026 (Nino 3.4)
   and Aug 2026 (DMI). The weekly series reach Nov 2026 and Sep 2026.
9. **Boundaries: geoBoundaries instead of GADM.** They contain the same 34 provinces, and
   geoBoundaries has an open CC BY licence that allows redistribution.
10. **Malaysian/Bruneian Borneo is excluded**, both from the cells' land share and from the hotspots.
