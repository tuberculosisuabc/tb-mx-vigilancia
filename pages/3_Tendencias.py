#Tendencias
#Tasa de TB-MDR por año y distribución de linajes por año
import pandas as pd #para tablas
import plotly.express as px #para gráficos
import plotly.graph_objects as go #para gráficos
import streamlit as st

from db import get_lineage_by_year, get_mdr_trend #Consultas de Neo4j
from utils import (AXIS_GRID, AXIS_PLAIN, LINEAGE_COLORS, LINK, lineage_es, page_header, 
                   render_footer, section, setup_page, show_fig, style_fig)

#Configura la página, título, encabezado y navegación
setup_page("Tendencias")
page_header(
    "Tendencias Temporales",
    """Evolución de la TB-MDR y distribución de linajes por año (solo genomas con QC aprobado y año
    de colección conocido).""",
)

# Bloque 1: Tasa de TB-MDR por año
section("Tasa de TB-MDR por año")

YEAR_AXIS = dict(AXIS_PLAIN, tickmode="linear", dtick=1) #Eje X con una marca por año
Y_LABEL   = "Número de muestras"

with st.spinner("Cargando tendencias..."):
    df_trend = pd.DataFrame(get_mdr_trend()) #Conteo por año: total de muestras, casos TB-MDR y tasa TB-MDR (%)

fig = go.Figure() #Gráfica combinanda
fig.add_trace(go.Bar( #Total de muestras
    x=df_trend["year"], y=df_trend["total"],
    name="Total muestras",
    marker_color="#B0C9B8",
    hovertemplate="<b>%{x}</b><br>Total: %{y}<extra></extra>",
))
fig.add_trace(go.Bar( #TB-MDR
    x=df_trend["year"], y=df_trend["mdr"],
    name="TB-MDR",
    marker_color="#C44B2B",
    hovertemplate="<b>%{x}</b><br>TB-MDR: %{y}<extra></extra>",
))
fig.add_trace(go.Scatter( #Tasa TB-MDR, línea
    x=df_trend["year"], y=df_trend["mdr_rate"],
    name="Tasa TB-MDR (%)",
    mode="lines+markers",
    line=dict(color=LINK, width=2.5),
    marker=dict(size=7, color=LINK),
    yaxis="y2",
    hovertemplate="<b>%{x}</b><br>Tasa TB-MDR: %{y}%<extra></extra>",
))
style_fig( #Estilo de gráfica
    fig, height=400, margin=dict(t=40, b=40, l=60, r=60),
    legend=dict(orientation="h", y=1.08),
    barmode="overlay",
    hovermode="x unified",
    xaxis=YEAR_AXIS,
    yaxis=dict(AXIS_GRID, title=Y_LABEL),
    yaxis2=dict(title="Tasa TB-MDR (%)", overlaying="y", side="right", showgrid=False, color=LINK,
                range=[0, max(df_trend["mdr_rate"].max() * 1.3, 30)]),
)
show_fig(fig)

# Bloque 2: Linajes por año 
section("Distribución de Linajes por Año")

df_lin = pd.DataFrame(get_lineage_by_year()) #Toma datos, muestras por año y linaje principal

if not df_lin.empty:
    df_lin["lineage"] = df_lin["lineage"].map(lineage_es) #Traduce el linaje
    df_lin = df_lin.groupby(["year", "lineage"], as_index=False)["n"].sum() #Agrupa por etiqueta
  
    labels = {"n": Y_LABEL, "year": "Año", "lineage": "Linaje"} #Gráfico de barra
    fig2 = px.bar(df_lin, x="year", y="n", color="lineage", barmode="stack",
                  color_discrete_map=LINEAGE_COLORS, labels=labels, #Leyenda; orden de información
                  category_orders={"lineage": ["L1", "L2", "L3", "L4", "Mixta"]})
    style_fig(fig2, height=380, margin=dict(t=60, b=40, l=60, r=20),
              legend=dict(orientation="h", x=0.5, xanchor="center", y=1.02, yanchor="bottom", #Leyenda; ubicación
                          title=dict(text="Linaje: ", side="left")),
              hovermode="x unified",
              xaxis=YEAR_AXIS, yaxis=dict(AXIS_GRID, title=Y_LABEL))
    show_fig(fig2)

# Bloque 3: Tabla de datos (desplegable) 
with st.expander("Ver datos crudos de tendencias"):
  tabla_trend = (
        df_trend.rename(columns={"year": "Año", "total": "Total", #renombrar a español
                                 "mdr": "TB-MDR", "mdr_rate": "Tasa TB-MDR (%)"})
        .set_index("Año")                                    
        .style.format({"Tasa TB-MDR (%)": "{:.1f}"})        
    )
  st.table(tabla_trend)

render_footer()
