#Mapa
#Muestra la distribución por estado de muestras aprobadas, casos TB-MDR y TB-XDR
import pandas as pd  #para tablas
import plotly.graph_objects as go #para gráficos
import streamlit as st

from db import get_cases_by_state #consultas de Neo4j
from utils import BG, TEXT_DARK, TEXT_MUTED, page_header, render_footer, section, setup_page, show_fig, style_fig

#Configura la página, título, encabezado y navegación
setup_page("Mapa")
page_header(
    "Distribución Territorial de Tuberculosis",
    """Mapa interactivo que muestra la distribución geográfica de muestras de tuberculosis por estado,
    con filtros para visualizar el total de genomas y los casos TB-MDR y TB-XDR.""",
)

# Bloque 1: Mapa
# Controles del mapa
METRICS = {"Total de muestras": "total", "Casos TB-MDR": "mdr", "Casos TB-XDR": "xdr"} #Filtros
metric = st.radio("Métrica", options=list(METRICS), horizontal=True) #escala de color
metric_col = METRICS[metric]

with st.spinner("Cargando mapa..."):
    df = pd.DataFrame(get_cases_by_state()) #Toma datos a presentar

#Mapa
fig = go.Figure(go.Scattergeo(
    lat=df["lat"], #Un círculo por estado, ubicado en sus coordenadas
    lon=df["lon"],
    text=df["state"],
    hovertext=df.apply(lambda r: ( #Info al pasar el cursor
        f"<b>{r['state']}</b><br>Total: {r['total']}<br>TB-MDR: {r['mdr']}<br>TB-XDR: {r['xdr']}"
    ), axis=1),
    hoverinfo="text",
    marker=dict(
        size=df[metric_col] ** 0.55 * 5, #Tamaño del círculo ajustado al conteo
        color=df[metric_col],
        colorscale="YlOrRd", #Escala de color amarillo -> rojo
        showscale=True,
        colorbar=dict(
            title=dict(text=metric, font=dict(color=TEXT_MUTED)),
            thickness=12,
            len=0.5,
            bgcolor="rgba(0,0,0,0)",
            tickfont=dict(color=TEXT_MUTED),
        ),
        line=dict(color=TEXT_DARK, width=1),
        opacity=0.85,
        sizemode="area",
        sizemin=6,
    ),
    mode="markers+text",
    textposition="top center",
    textfont=dict(color=TEXT_DARK, size=9),
))
fig.update_geos( #Estilo del mapa base, colores
    visible=True,
    resolution=50,
    showcountries=True,
    countrycolor="#C8C4BC", 
    showcoastlines=True,
    coastlinecolor="#C8C4BC",
    showland=True,
    landcolor="#93bf96",
    showocean=True,
    oceancolor="#93bcbf",
    showlakes=False,
    lataxis_range=[13, 33],  #Región mostrada (recorte a México)
    lonaxis_range=[-120, -85],
    bgcolor=BG,
)
style_fig(fig, height=520, margin=dict(t=10, b=10, l=0, r=0)) #Tamaño del mapa
show_fig(fig)

#Bloque 2: Tabla de datos por estado
section("Datos por Estado") #Subtítulo
#Columnas de la tabla
df_display = df[["state", "total", "mdr", "xdr"]].copy() 
df_display["mdr_rate"] = (df_display["mdr"] / df_display["total"] * 100).round(1).astype(str) + "%"
df_display.columns = ["Estado", "Total", "TB-MDR", "TB-XDR", "Tasa TB-MDR"]
df_display = df_display.sort_values("Total", ascending=False).reset_index(drop=True)

st.table(df_display.set_index("Estado"))

render_footer()
