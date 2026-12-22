#Muestras
#Tabla filtrable de las muestras, con indicadores y gráficas 
import pandas as pd  #para tablas
import plotly.express as px #para gráficos
import streamlit as st

from db import get_drtypes, get_samples_table, get_states, get_years #Consulta de Neo4j
from utils import (AXIS_GRID, AXIS_PLAIN, BG, DRTYPE_COLORS, DRTYPE_ICONS, DRTYPE_LABELS,
                   LINEAGE_COLORS, drtype_es, drug_es, lineage_es, page_header, render_footer,
                   section, setup_page, show_fig, style_fig, sublineage_es)

#Configura la página, título, encabezado y navegación
setup_page("Muestras")
page_header("Explorador de Muestras", "Filtra y explora los aislamientos secuenciados.")

#Bloque 1: Filtros 
section("Filtros") #Subtítulo
f1, f2, f3, f4 = st.columns(4) #Divide pantalla en 4
with f1:
    state_sel = st.multiselect("Estado", get_states()[1:], placeholder="Todos los estados") #Lista de estados, permite seleccionar varios
with f2:    
    orden = list(DRTYPE_LABELS) # Lista de perfiles de resistencia a seleccionar
    drtypes = sorted(get_drtypes(), key=lambda d: orden.index(d) if d in orden else len(orden))
    drtype_sel = st.multiselect("Perfil de resistencia", drtypes, default=drtypes, format_func=drtype_es)
with f3:
    year_sel = st.multiselect("Año de colección", get_years(), placeholder="Todos los años") #Años disponibles, permite seleccionar varios
with f4:
    qc_only = st.checkbox("Solo genomas con QC aprobado", value=True) #Casilla; genomas QC aprobados 

with st.spinner("Cargando muestras..."): #Consulta la tabla con los filtros seleccionados
    df = pd.DataFrame(get_samples_table(
        drtype_filter=drtype_sel or None, # lista de tipos de resistencia, o None = todos
        state_filter=state_sel or None, # lista de estados, o None = todos
        year_filter=year_sel or None, # lista de años, o None = todos
        qc_only=qc_only,
    ))

#Bloque 2: Datos encontrados 
section(f"Muestras encontradas") #Subtítulo

if df.empty: #Si no hay muestras
    st.warning("No hay muestras con los filtros seleccionados.")
    st.stop() #Detiene la página

k1, k2, k3, k4 = st.columns(4) #Indicadores de la selección
k1.metric("Total", len(df))
k2.metric("TB-MDR", int((df["is_mdr"] == "Yes").sum()))
k3.metric("TB-XDR", int((df["is_xdr"] == "Yes").sum()))
k4.metric("Estados", df.loc[df["state"].fillna("") != "", "state"].nunique())

# Valores de la base (en inglés) a español
df["drtype"] = df["drtype"].map(drtype_es)
df["lineage"] = df["lineage"].map(lineage_es)
df["sub_lineage"] = df["sub_lineage"].map(sublineage_es)
df["resistant_drugs"] = df["resistant_drugs"].fillna("").apply(
    lambda d: ", ".join(drug_es(x.strip()) for x in d.split(";") if x.strip()))
df["year"] = pd.to_numeric(df["year"], errors="coerce").map(
    lambda y: str(int(y)) if pd.notna(y) else "—")   # año desconocido o rango de fechas
df["state"] = df["state"].fillna("").replace("", "—")
df["drtype_icon"] = df["drtype"].map(DRTYPE_ICONS).fillna("⚪") + " " + df["drtype"].fillna("") #Icono y color

display_cols = { #Columnas que se muestran en la tabla de datos
    "sample_id": "BioSample",
    "run_id": "Run SRA",
    "drtype_icon": "Resistencia",
    "lineage": "Linaje",
    "sub_lineage": "Sub-linaje",
    "state": "Estado",
    "year": "Año",
    "median_depth": "Profundidad",
    "resistant_drugs": "Fármacos resist.",
}

st.dataframe( #Tabla 
    df[list(display_cols)].rename(columns=display_cols),
    use_container_width=True,
    hide_index=True,
    height=480,
    column_config={
        "BioSample": st.column_config.TextColumn(width="small"),
        "Run SRA": st.column_config.TextColumn(width="small"),
        "Resistencia": st.column_config.TextColumn(width="medium"),
        "Año": st.column_config.TextColumn(width="small"),
        "Profundidad": st.column_config.NumberColumn(format="%.1f×", width="small"),
        "Fármacos resist.": st.column_config.TextColumn(width="large"),
    },
)

#Bloque 3: Distribución de la selección
section("Distribución en Selección Actual") #Subtítulo
 
ch1, ch2 = st.columns(2) #Divide pantalla

with ch1: #Perfil de resistencia: Gráfica de barras
    drtype_counts = df["drtype"].value_counts().rename_axis("drtype").reset_index(name="count")
    fig1 = px.bar(drtype_counts, x="count", y="drtype", orientation="h",
                  color="drtype", color_discrete_map=DRTYPE_COLORS,
                  labels={"count": "Muestras", "drtype": ""})
    style_fig(fig1, height=260, margin=dict(t=10, b=10, l=10, r=40), showlegend=False,
              xaxis=AXIS_GRID, yaxis=dict(AXIS_PLAIN, autorange="reversed"))
    show_fig(fig1)

with ch2: #Distribución de linajes: Gráfico de dona
    lin_counts = df["lineage"].value_counts().rename_axis("lineage").reset_index(name="count")
    fig2 = px.pie(lin_counts, values="count", names="lineage", hole=0.5,
                  color="lineage", color_discrete_map=LINEAGE_COLORS)
    fig2.update_traces(textposition="outside", textfont_size=10,
                       marker=dict(line=dict(color=BG, width=2)))
    style_fig(fig2, height=260, margin=dict(t=10, b=10, l=0, r=0), legend=dict(font=dict(size=10)))
    show_fig(fig2)

render_footer()
