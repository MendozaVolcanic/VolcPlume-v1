# Literatura: Monitoreo de Plumas Volcanicas y SO2 Satelital

## Fuentes de Datos Disponibles

### 1. TROPOMI / Sentinel-5P (FUENTE PRINCIPAL)
- Datos en GEE: `COPERNICUS/S5P/NRTI/L3_SO2` (NRT) y `COPERNICUS/S5P/OFFL/L3_SO2`
- Banda clave: `SO2_column_number_density_15km` (para plumas volcanicas elevadas)
- Resolucion: ~3.5 x 7 km
- Cobertura: diaria global, desde julio 2018
- Latencia NRT: ~3 horas
- Formato: NetCDF4 (L2), HDF5 (L3 en GEE)
- Acceso: GEE API, Copernicus Dataspace, NASA Earthdata — GRATIS

### 2. VolcPlume Portal (ICARE/AERIS)
- URL: https://www.icare.univ-lille.fr/volcplume/ y https://volcplume.aeris-data.fr
- Portal padre: VSO (Volcano Space Observatory): https://vso.icare.univ-lille.fr/
- Productos: SO2 columna, aerosol index, altura de capa, RGB composites, masa diaria SO2
- Satelites: TROPOMI, IASI, OMPS, OMI, CALIPSO, GOES/MSG/Himawari, MODIS
- Incluye SO2 Flux Calculator
- Acceso: web portal gratuito, NO tiene API publica

### 3. SACS (Support to Aviation Control Service)
- URL: https://sacs.aeronomie.be/
- Operador: BIRA-IASB (Belgica), iniciado por ESA
- Deteccion automatica mundial de plumas volcanicas SO2/ceniza
- Alertas por email con tasa >95% de verdaderos positivos
- Satelites: TROPOMI, GOME-2, OMI, OMPS, AIRS, IASI
- Suscripcion gratuita a alertas

### 4. CAMS (Copernicus Atmosphere Monitoring Service)
- URL: https://atmosphere.copernicus.eu/
- API: cdsapi Python library
- Productos: SO2 columna total + PRONOSTICO 5 dias de transporte
- Formato: GRIB/NetCDF via ADS
- Acceso: GRATIS con cuenta ADS
- Fortaleza unica: PREDICE hacia donde ira la pluma

### 5. NASA OMI/OMPS
- URL: https://so2.gsfc.nasa.gov/
- Productos: SO2 columna (OMI desde 2004, OMPS desde 2012)
- Acceso: NASA Earthdata (gratuito)
- Archivo historico desde 1979 (TOMS)

### 6. NOAA/CIMSS VOLCAT
- URL: https://volcano.ssec.wisc.edu/blog/
- Deteccion automatica SO2/ceniza con CrIS + VIIRS + GOES
- 4x diario cobertura global (dia Y noche)
- Alertas automaticas por email/SMS

### 7. Buenos Aires VAAC
- URL: https://www.smn.gob.ar/vaac
- Cubre TODOS los volcanes chilenos
- Advisories de ceniza volcanica (VAA) en formato ICAO

## Herramientas Python

### Para TROPOMI SO2:
| Herramienta | GitHub | Proposito |
|-------------|--------|-----------|
| tropomi-emission-source | bazsimarkus/tropomi-emission-source | Calculo automatico masa SO2. FastAPI REST. 8 algoritmos segmentacion. DOI:10.3389/feart.2022.1064171 |
| tropomi_download (VolcView) | ibrewster/tropomi_download | Descarga TROPOMI SO2, genera imagenes. Usado por Alaska Volcano Observatory |
| s5p-tools | bilelomrani1/s5p-tools | Descarga + preprocesamiento S5P con sentinelsat + HARP |
| pytropomi | bugsuse/pytropomi | Descarga productos L1B/L2 |
| earthaccess | NASA | Busqueda + descarga NASA Earthdata |
| cdsapi | ECMWF | Descarga CAMS desde ADS |
| harp | Atmospheric Toolbox | Conversion L2 a L3, regridding |
| ee | Google | Google Earth Engine Python API |
| satpy | pytroll | Lectura multi-sensor incluyendo composites SO2 |

### Papers con GEE:
- Massimetti et al. (2025) — SNIC + K-means para SO2 volcanico global en GEE
  DOI: buscar en Remote Sensing 17(3):534
- Piscini & Lombardo (2024) — Random Forest + Cloud Top Height en GEE
  Validado en Villarrica, Chile

## Aplicaciones Chilenas
- Calbuco 2015: SO2 a ~15 km altura, overshooting a 20 km (GOME-2)
- Villarrica: incluido en validacion de algoritmos AI TROPOMI
- TROPOMI detecta tendencias positivas de SO2 en volcanes sudamericanos

## Items NO encontrados
- API publica de VolcPlume portal
- API publica de MOUNTS
- API de VOLCAT (NOAA/CIMSS)
- Herramientas Python especificas para IASI volcanico
- Acceso programatico a alertas SACS (solo email)
