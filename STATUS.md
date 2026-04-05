# STATUS — VolcPlume-v1

## Estado actual
Proyecto nuevo — en fase de planificacion e investigacion.

## Objetivo
Monitoreo automatizado de SO2 y plumas volcanicas para 43 volcanes chilenos.

## Ultimos cambios
- 2026-04-05: Creacion del proyecto, literatura y fuentes documentadas

## Problemas conocidos
- GEE requiere autenticacion (service account para GitHub Actions)
- TROPOMI solo pasa 1x/dia (gap temporal vs GOES)
- VolcPlume portal no tiene API (solo web manual)

## Proximo paso
- Configurar GEE API
- Extraer primera serie temporal SO2 para Villarrica como piloto
- Suscribirse a alertas SACS

## Archivos clave
- `docs/literatura_volcplume.md` — revision de literatura y fuentes
- `PLAN.md` — plan de proyecto y arquitectura
