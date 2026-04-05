# VolcPlume-v1 — Plan de Proyecto

## Objetivo
Monitoreo automatizado de emisiones de SO2 y plumas volcanicas para 43 volcanes chilenos, integrando multiples fuentes satelitales.

## Por que importa
- El SO2 es indicador directo de desgasificacion magmatica
- Un volcan puede emitir SO2 SIN anomalia termica detectable
- Complementa directamente VRP termico (Mirova-v1) y deformacion (LiCSAR-v1)
- TROPOMI tiene datos diarios gratuitos desde 2018
- CAMS puede PREDECIR hacia donde va la pluma (aviacion)

## Arquitectura
```
TROPOMI Sentinel-5P (via GEE o descarga directa)
    + SACS alertas (email subscription)
    + CAMS pronosticos (via cdsapi)
    |
    v
VolcPlume-v1/
├── config_volcanes.py        — 43 volcanes + ROIs para extraccion SO2
├── tropomi_extractor.py      — Extrae SO2 diario por volcan desde GEE
├── cams_forecast.py          — Descarga pronostico SO2 de CAMS
├── so2_baseline.py           — Linea base de SO2 por volcan
├── anomaly_detector.py       — Detecta emisiones anomalas
├── alert_generator.py        — Genera alertas markdown
├── visualizador.py           — Series temporales SO2 + mapas
├── docs/index.html           — Dashboard GitHub Pages
└── .github/workflows/
    └── volcplume.yml         — Workflow diario
```

## Fases

### Fase 1: TROPOMI SO2 via GEE (semana 1)
1. Configurar Google Earth Engine API
2. Extraer SO2 diario (banda 15km) para ROI de cada volcan
3. Guardar series temporales CSV
4. Visualizacion basica por volcan

### Fase 2: Baseline y anomalias (semana 2)
5. Construir baseline estacional de SO2 por volcan
6. Detectar emisiones anomalas (>2sigma o >N DU)
7. Filtrar falsos positivos (nubes, background antropogenico)

### Fase 3: Multi-fuente (semana 3)
8. Integrar alertas SACS (email parsing)
9. Integrar pronostico CAMS (direccion de pluma)
10. Cross-reference con datos termicos VRP

### Fase 4: Dashboard (semana 4)
11. Series temporales SO2 por volcan
12. Mapa de emisiones actuales
13. Pronostico de dispersion de pluma (CAMS)
14. Tabla de alertas activas

## Google Earth Engine Script Base
```python
import ee
ee.Initialize()

# ROI para un volcan (ejemplo Villarrica)
point = ee.Geometry.Point([-71.93, -39.42])
roi = point.buffer(20000)  # 20km radio

# TROPOMI SO2 NRT
collection = ee.ImageCollection('COPERNICUS/S5P/NRTI/L3_SO2') \
    .filterDate('2026-01-01', '2026-04-05') \
    .filterBounds(roi) \
    .select('SO2_column_number_density_15km')

# Extraer serie temporal
def extract_so2(image):
    stats = image.reduceRegion(
        reducer=ee.Reducer.mean(),
        geometry=roi,
        scale=7000
    )
    return image.set('so2_mean', stats.get('SO2_column_number_density_15km'))

results = collection.map(extract_so2)
```

## Suscripciones necesarias
1. Google Earth Engine (gratis, requiere cuenta)
2. SACS email alerts (gratis, suscripcion en https://sacs.aeronomie.be/)
3. CAMS ADS account (gratis, https://ads.atmosphere.copernicus.eu/)
4. NASA Earthdata (ya tienes cuenta)

## Dashboard
- Carpeta en Automatizacion web (no repo separado)
- Series temporales SO2 por volcan
- Mapa de emisiones actuales (ultimo sobrevuelo)
- Pronostico de dispersion (CAMS 5 dias)
- Tabla de alertas (anomalias detectadas + alertas SACS)

## Dependencias
- earthengine-api (GEE)
- cdsapi (CAMS)
- numpy, pandas (analisis)
- matplotlib, folium (visualizacion)
