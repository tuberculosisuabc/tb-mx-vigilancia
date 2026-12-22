# SVG-TB-MX · Sistema de Vigilancia Genómica de Tuberculosis en México
 
Sistema que reúne los genomas públicos de *Mycobacterium tuberculosis* de México disponibles en NCBI,
los analiza con TB-Profiler para identificar linaje y resistencia a fármacos, guarda los resultados en
una base de datos de grafos (Neo4j) y los presenta en una página web.
 
**Página web:** https://tb-mx-vigilancia.streamlit.app
 
`La resistencia reportada es genotípica(predicha a partir de mutaciones conocidas) y las muestras provienen de datos públicos, por lo que no son representativas de todos los casos de TB en México.`
 
---
 
## Cómo funciona
<img width="1828" height="1031" alt="image" src="https://github.com/user-attachments/assets/2ed6b46d-7de4-4fa9-baf5-4767792fa040" />

**Todo se ejecuta automáticamente con GitHub Actions:**
 
| Workflow | Cuándo corre | Función |
|---|---|---|
| **Actualizar pipeline TB-MX** (`pipeline.yml`) | Día 1 de cada dos meses (06:00 UTC) y a mano | Busca muestras nuevas, las analiza, actualiza Neo4j, publica los resultados JSON como release y guarda `metadata_cleaned.csv`. Procesa hasta 25 runs por corrida y se relanza solo si quedan pendientes. |
| **Recargar datos históricos en Neo4j** (`reload_neo4j.yml`) | Solo a mano | Vacía Neo4j y reconstruye todo el grafo desde el último release de datos, sin volver a correr TB-Profiler. Se usa después de cambiar los scripts 03 o 04. |
| **Mantenimiento** (`mantenimiento.yml`) | Cada 4 horas | Mantiene activos los servicios gratuitos: reactiva los workflows programados, consulta Neo4j para que no se pause y visita la página para que Streamlit no la duerma. |
 
## Estructura del repositorio
```
tb-mx-vigilancia/	
├──.github/workflows/	Automatización a través de GitHub Actions
│  ├──mantenimiento.yml	Activa Streamlit, Neo4j y GitHub
│  ├──pipeline.yml	Actualización bimestral completa
│  └──reload_neo4j.yml	Recarga la base desde el último reléase
├──.streamlit/	
│  └──config.toml	Establece formato de la página web
├──pages/	Páginas del sitio web
│  ├──1_Farmacorresistencia.py	Clasificación y conteo de resistencia
│  ├──2_Mapa.py	Muestras por estado
│  ├──3_Tendencias.py	Tasa TB-MDR y tendencias
│  ├──4_Linajes.py	Distribución de linajes y sublinajes
│  ├──5_Mutaciones.py	Mutaciones frecuentes y mapa de calor
│  ├──6_Muestras.py	Tabla de BioSample, datos crudos
│  ├──7_Base_de_datos.py	Describe el modelo de grafos y conteos
│  └──8_Acerca_del_Proyecto.py	Presenta al equipo de trabajo
├──pipeline/	Procesamiento de datos
│  ├──01_fetch_ncbi.py	Busca en NCBI nuevas muestras
│  ├──02_run_tbprofiler.py	Descarga SRA y corre TB-Profiler
│  ├──03_build_graph_csvs.py	Convierte JSONs en nodos y relaciones
│  └──04_load_neo4j.py	Carga CSVs a Neo4j
├──.gitignore	Archivos que nunca se suben
├──.python-version	Versión de Python necesaria (3.12)
├──Inicio.py	Home de la página web
├──README.md	Descripción y funcionamiento del sistema
├──SVG-TB-MX.png	Logo del sistema
├──db.py	Conexión y consultas a Neo4j
├──metadata_cleaned.csv	Metadata de todas las muestras consultadas
├──requirements.txt	Librerías necesarias para la página web
└──utils.py	Estilo, traducciones y elementos página web
```

 
Los resultados de TB-Profiler (un JSON por run) no se guardan en el repositorio. Se publican como
**releases** de GitHub con `-data` en el nombre, y cada corrida del pipeline descarga el más reciente.
 
## Criterios del análisis
 
- **Muestras incluidas:** BioSamples de *M. tuberculosis* con México como país de origen. Se excluyen
  cepas de laboratorio (H37Rv/H37Ra) y cultivos *in vitro*.
- **Un resultado por muestra:** si un BioSample tiene varios runs, se usa el de mayor profundidad entre
  los que pasan QC. Los BioSamples sin run en SRA también se guardan, marcados como `no_run`.
- **Control de calidad:** profundidad mediana ≥ 10× y ≥ 90 % de lecturas mapeadas. Las estadísticas de
  la web usan solo genomas que pasan QC. A excepción de 'Base de Datos' donde se puede filtrar.
- **Especie:** los genomas de *M. bovis* y *M. africanum* (linajes La1–La3, L5, L6 y L9) se guardan en
  Neo4j pero se excluyen de las estadísticas.
- **Resistencia:** clasificación de TB-Profiler según las definiciones de la OMS (TB-RR, TB-MDR,
  TB-pre-XDR, TB-XDR, TB-Hr).
 
## Cuentas y credenciales
 
El sistema usa tres servicios gratuitos: **GitHub** (código y automatización), **Neo4j AuraDB Free**
(base de datos) y **Streamlit Community Cloud** (página web).
 
Las credenciales de Neo4j nunca se escriben en el código, se guardan como secretos 
 
## Convenciones
 
- Comentarios, mensajes y textos de la página web en español.
- Nombres de archivos, variables y funciones, y el modelo de datos de Neo4j (etiquetas, propiedades
  y valores como `MDR-TB` o `PASS`), en inglés por convención. Son traducidos para ser mostrados. 
 
 
## Equipo
 
Proyecto de la Universidad Autónoma de Baja California (UABC). Los integrantes y colaboradores
aparecen en la página **Acerca del Proyecto** del sitio.

## Descargo de Responsabilidad
Esta herramienta es exclusivamente para fines de investigación científica. No ha sido aprobada, autorizada ni licenciada por ninguna autoridad reguladora. Los datos presentados no deben utilizarse como base para diagnóstico clínico, tratamiento de pacientes ni ensayos clínicos en humanos. Al utilizar esta plataforma, el usuario reconoce y acepta estas condiciones.
