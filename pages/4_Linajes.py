#Linajes
#Distribución de linajes y sublinajes
import pandas as pd  #para tablas
import plotly.express as px #para gráficos
import plotly.graph_objects as go #para gráficos
import streamlit as st

from db import get_lineage_dist #Consultas de Neo4j
from utils import (AXIS_GRID, AXIS_PLAIN, BG, LINEAGE_COLORS, LINEAGE_DESCRIPTIONS, TEXT_DARK,
                   TEXT_MUTED, lineage_es, page_header, render_footer, section, setup_page,
                   show_fig, style_fig, sublineage_es)

#Configura la página, título, encabezado y navegación
setup_page("Linajes")
page_header(
    "Distribución de Linajes",
    """Linajes y sub-linajes de <i>M. tuberculosis</i> identificados con TB-Profiler en los genomas
    con QC aprobado.""",
)

# Limpiar datos de linajes y sublinajes
df_lin = pd.DataFrame(get_lineage_dist())
df_lin = df_lin[df_lin["count"].fillna(0) > 0].copy() #Quita linajes sin muestras
df_lin["lineage"] = df_lin["lineage"].map(lineage_es) #Traduce el nombre de cada lianje
df_lin["sub_lineages"] = df_lin["sub_lineages"].apply( #Toma sublinajes y formatea con utils
    lambda subs: [sublineage_es(s) for s in subs if s] if isinstance(subs, list) else []
)
df_lin = (df_lin.groupby("lineage", as_index=False) #Agrupa para conteos
          .agg(count=("count", "sum"),
               sub_lineages=("sub_lineages", lambda x: sorted({s for subs in x for s in subs})))
          .sort_values("count", ascending=False))
df_lin["description"]  = df_lin["lineage"].map(LINEAGE_DESCRIPTIONS).fillna(df_lin["lineage"]) #Descripción en español
df_lin["sub_lineages"] = df_lin["sub_lineages"].apply(lambda subs: ", ".join(subs) or "—") #Sublinaje como texto, - si no hay

#Bloque 1: Distribución global
section("Distribución Global")

col1, col2 = st.columns(2)

with col1:
    fig_donut = px.pie(df_lin, values="count", names="lineage", hole=0.55, #Gráfica de dona: porcentaje por lianje
                       color="lineage", color_discrete_map=LINEAGE_COLORS,
                       custom_data=["description"])
    fig_donut.update_traces(
        textposition="outside",
        textfont_size=11,
        hovertemplate="<b>%{label}</b><br>%{customdata[0]}<br>Muestras: %{value}<br>%{percent}<extra></extra>", #Info al pasar el cursor
        marker=dict(line=dict(color=BG, width=2)),
    )
    style_fig(fig_donut, height=500, margin=dict(t=30, b=30, l=0, r=0), legend=dict(orientation="v"),
              annotations=[dict(text=f"<b>{df_lin['count'].sum()}</b><br>genomas", x=0.5, y=0.5,
                                font_size=13, font_color=TEXT_DARK, showarrow=False)])
    show_fig(fig_donut)

with col2:
    fig_bar = go.Figure(go.Bar( #Grágico de barras horizontales, mismo conteos
        y=df_lin["lineage"],
        x=df_lin["count"],
        orientation="h",
        marker_color=[LINEAGE_COLORS.get(l, "#64748b") for l in df_lin["lineage"]],
        text=df_lin["count"],
        textposition="outside",
        textfont=dict(color=TEXT_MUTED, size=11),
        customdata=df_lin[["description", "sub_lineages"]].values,
        hovertemplate=("<b>%{y}</b><br>%{customdata[0]}<br>"
                       "Muestras: %{x}<br>Sub-linajes: %{customdata[1]}<extra></extra>"),
    ))
    style_fig(fig_bar, height=320, margin=dict(t=10, b=10, l=10, r=60),
              xaxis=AXIS_GRID, yaxis=dict(AXIS_PLAIN, autorange="reversed"))
    show_fig(fig_bar)

# Bloque 2 : Tabla con detalles de linaje
section("Detalle de Linajes")

df_display = df_lin[["lineage", "description", "count", "sub_lineages"]].copy()
df_display.columns = ["Linaje", "Descripción", "Muestras", "Sub-linajes observados"]

st.table(df_display.set_index("Linaje"))

render_footer()
