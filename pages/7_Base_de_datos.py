#Base de datos
#Conteos de la base de datos gráfica, descripción de nodos y relaciones. Consola para ejecutar Cypher
import pandas as pd  #para tablas
import streamlit as st

from db import get_driver, query as run_query #Consultas de Neo4j, query
from utils import page_header, render_footer, section, setup_page

#Configura la página, título, encabezado y navegación
setup_page("Base de datos") #Subtítulo y descripción
page_header( 
    "Base de Datos",
    """Grafo de vigilancia genómica de <em>Mycobacterium tuberculosis</em> en México, alojado en Neo4j AuraDB.
    Neo4j es una base de datos de grafos que usa el lenguaje Cypher para consultar y visualizar datos.
    Permite hacer consultas avanzadas sin descargar nada, a través de su navegador público.""",
    sample_size=False,
)


@st.cache_data(ttl=3600)
def fetch_stats():
    with get_driver().session() as s:
        total_nodes = s.run("MATCH (n) RETURN count(n) AS c").single()["c"] #Conteo nodos
        total_rels  = s.run("MATCH ()-[r]->() RETURN count(r) AS c").single()["c"] #Conteo relaciones
        rel_types   = s.run("CALL db.relationshipTypes() YIELD relationshipType RETURN count(relationshipType) AS c").single()["c"] #Tipo de relaciones
        node_types  = s.run("CALL db.labels() YIELD label RETURN count(label) AS c").single()["c"] #Tipo de nodo
    return { #Conteo, formato de número (miles)
        "node_types":  f"{node_types:,}",
        "total_nodes": f"{total_nodes:,}",
        "rel_types":   f"{rel_types:,}",
        "total_rels":  f"{total_rels:,}",
    }


#Bloque 1: Resumen de datos
section("Resumen")
try:
    stats = fetch_stats()
    c1, c2, c3, c4 = st.columns(4) #4 tarjetas con conteos
    for col, number, label in zip(
        [c1, c2, c3, c4],
        [stats["node_types"], stats["total_nodes"], stats["rel_types"], stats["total_rels"]],
        ["Tipos de nodos", "Nodos totales", "Tipos de relaciones", "Relaciones totales"],
    ):
        with col:
            st.markdown(
                f"<div class='stat-card'><div class='stat-number'>{number}</div>"
                f"<div class='stat-label'>{label}</div></div>",
                unsafe_allow_html=True,
            )
except Exception as e:
    st.warning(f"No se pudo conectar a Neo4j: {e}") #Mensaje si Neo4j no responde


# Las tablas de nodos y relaciones están escritas a mano. Conteo se lee de Neo4j. Conteos y formato. Para bloque 2 y 3
NODE_LABELS = ("BioSample", "SRARun", "Host", "Location", "BioProject",
               "Lineage", "TimePoint", "Drug", "Mutation")
REL_TYPES   = ("HAS_RUN", "FROM_HOST", "COLLECTED_IN", "PART_OF", "BELONGS_TO",
               "DETECTED_IN", "RESISTANT_TO", "HAS_MUTATION", "CONFERS_RESISTANCE")

@st.cache_data(ttl=3600) # Guarda el resultado 1 hora: Neo4j se consulta como máximo una vez por hora.
def fetch_counts(labels, rel_types):
    """Cantidad actual de nodos de cada etiqueta y de relaciones de cada tipo en Neo4j."""
    with get_driver().session() as s: #Abre una sesión
        nodes = {l: s.run(f"MATCH (n:{l}) RETURN count(n) AS c").single()["c"] for l in labels} #Conteo por tipo de nodo
        rels  = {r: s.run(f"MATCH ()-[x:{r}]->() RETURN count(x) AS c").single()["c"] for r in rel_types} #Conteo por tipo de relacion
    return nodes, rels

try: #Si Neo4j no responde, muestra - en conteo
    node_counts, rel_counts = fetch_counts(NODE_LABELS, REL_TYPES)
except Exception:
    node_counts, rel_counts = {}, {}

def cantidad(counts, key):
    """Número con separador de miles (1,234), o "—" si no hay dato."""
    return f"{counts[key]:,}" if key in counts else "—"

# Bloque 2: Tabla de nodos
# Una fila por tipo de nodo: nombre, propiedad clave, propiedades y descripción 
section("Nodos y propiedades")  # Subtítulo
nodes_data = pd.DataFrame([
    ("BioSample",  "biosample_id",  "biosample_id, selected_run, n_runs, n_runs_with_result, processing_status, processing_error, sub_lineage, drtype, is_rr, is_mdr, is_xdr, is_mtb, species, mixed_infection, qc_pass, collection_date, isolation_source",
                                    "Muestra biológica (nodo central)"),
    ("SRARun",     "run_id",        "run_id, spots, median_depth, pct_mapped, qc_pass, fail_reasons, qc_warnings, num_dr_variants, num_other_variants, tb_profiler_version, db_version",
                                    "Run de secuenciación seleccionado de cada BioSample"),
    ("Host",       "host_id",       "host_id, host_type, host_sex, host_age, host_disease",
                                    "Hospedero de la muestra"),
    ("Location",   "state",         "state, country, lat, lon",
                                    "Estado de México"),
    ("BioProject", "bioproject_id", "bioproject_id, study_id",
                                    "Proyecto de NCBI"),
    ("Lineage",    "lineage_id",    "lineage_id, top_level, description, sample_count",
                                    "Linaje principal"),
    ("TimePoint",  "timepoint_id",  "timepoint_id, year, sample_count, mdr_count, mdr_rate, rr_count, rr_rate",
                                    "Año de colección, con conteos por año"),
    ("Drug",       "name",          "name, drug_class",
                                    "Fármaco y su grupo OMS"),
    ("Mutation",   "mutation_id",   "mutation_id, gene, nt_change, aa_change, variant_type, genome_pos, variant_class",
                                    "Variante en un gen de resistencia (mutation_id = gen_cambioNT)"),
], columns=["Nodo", "Clave (Key)", "Propiedades", "Descripción"])
nodes_data["Cantidad"] = [cantidad(node_counts, n) for n in nodes_data["Nodo"]] # Agrega la columna Cantidad: busca el conteo de cada nodo
st.table( # Muestra la tabla fija 
    nodes_data.set_index("Nodo").style #Nombre como primera columna
    .set_table_styles([{"selector": "th", "props": [("white-space", "nowrap")]}])
    .set_properties(subset=["Clave (Key)", "Cantidad"], **{"white-space": "nowrap"})
)

# Bloque 3: Tabla de relaciones
# Una fila por tipo de relación: nombre, propiedad clave, propiedades y descripción 
section("Relaciones")  # Subtítulo
rels_data = pd.DataFrame([
    ("BioSample", "HAS_RUN",            "SRARun",     "—",                          "Run seleccionado (el de mejor calidad)"),
    ("BioSample", "FROM_HOST",          "Host",       "—",                          "Hospedero de la muestra"),
    ("BioSample", "COLLECTED_IN",       "Location",   "—",                          "Estado donde se colectó"),
    ("BioSample", "PART_OF",            "BioProject", "—",                          "Proyecto de NCBI"),
    ("BioSample", "BELONGS_TO",         "Lineage",    "—",                          "Linaje principal"),
    ("BioSample", "DETECTED_IN",        "TimePoint",  "—",                          "Año de colección"),
    ("BioSample", "RESISTANT_TO",       "Drug",       "—",                          "Resistencia genotípica"),
    ("BioSample", "HAS_MUTATION",       "Mutation",   "allele_freq, variant_depth", "Todas las variantes detectadas"),
    ("Mutation",  "CONFERS_RESISTANCE", "Drug",       "confidence, who_confidence", "Confianza según el catálogo"),
], columns=["Nodo de Origen", "Relación", "Nodo Final", "Propiedades", "Descripción"])
rels_data["Cantidad"] = [cantidad(rel_counts, r) for r in rels_data["Relación"]] # Agrega la columna Cantidad: busca el conteo de cada relación
rels_data["Relación"] = "[:" + rels_data["Relación"] + "]" #Relación en formato Cypher
st.table(
    rels_data.set_index("Relación").style #Nombre como primera columna
    .set_table_styles([{"selector": "th", "props": [("white-space", "nowrap")]}])
    .set_properties(subset=["Nodo de Origen", "Nodo Final", "Cantidad"], **{"white-space": "nowrap"})
)

# Bloque 4: Consola Cypher
section("Explorar a través de Neo4j Cypher")

st.markdown("""
<p class='texto' style='font-size:0.9rem'>
    Escribe una consulta Cypher de solo lectura (<code>MATCH</code>) 
    para explorar el grafo directamente.
</p>
""", unsafe_allow_html=True)

default_query = """MATCH (s:BioSample)-[:RESISTANT_TO]->(d:Drug)
RETURN d.name AS drug, count(s) AS samples
ORDER BY samples DESC
LIMIT 10"""

user_query = st.text_area(
    "Consulta Cypher",
    value=default_query,
    height=120,
    label_visibility="collapsed"
)

col_run, col_info = st.columns([1, 5])
with col_run:
    run_btn = st.button("▶ Ejecutar", type="primary", use_container_width=True)
with col_info:
    st.markdown(
        "<p style='color:#7A9A8A;font-size:0.78rem;padding-top:8px'>"
        "Solo se permiten consultas de lectura (MATCH). "
        "Las operaciones de escritura están bloqueadas.</p>",
        unsafe_allow_html=True
    )

if run_btn and user_query.strip():
    try:
        with st.spinner("Ejecutando..."):
            results = run_query(user_query)
        if results:
            st.dataframe(pd.DataFrame(results), use_container_width=True)
            st.caption(f"{len(results)} resultado(s)")
        else:
            st.info("La consulta no devolvió resultados.")
    except ValueError as e:
        st.error(f"⛔ Operación no permitida: {e}")
    except Exception as e:
        st.error(f"Error en la consulta: {e}")
st.markdown("")
st.link_button("Conoce más sobre Neo4j →", "https://neo4j.com/", type="secondary")

# Bloque 5: Ejemplos de consultas Cypher
section("Ejemplos de consultas Cypher")

q1, q2 = st.columns(2)
with q1:
    st.markdown("**Tendencia MDR por año**")
    st.code("""MATCH (t:TimePoint)
WHERE t.sample_count > 0
RETURN t.year, t.mdr_rate
ORDER BY t.year""", language="cypher")

    st.markdown("**Linajes en un estado**")
    st.code("""MATCH (r:BioSample)-[:COLLECTED_IN]->(l:Location {state:'Guerrero'})
MATCH (r)-[:BELONGS_TO]->(lin:Lineage)
RETURN lin.lineage_id, count(r) AS n
ORDER BY n DESC""", language="cypher")

with q2:
    st.markdown("**Casos TB-MDR por estado**")
    st.code("""MATCH (s:BioSample {qc_pass:'PASS'})-[:COLLECTED_IN]->(l:Location)
RETURN l.state, count(s) AS total,
       sum(CASE WHEN s.is_mdr = 'Yes' THEN 1 ELSE 0 END) AS mdr
ORDER BY mdr DESC""", language="cypher")

    st.markdown("**Mutaciones más frecuentes**")
    st.code("""MATCH (r:BioSample)-[:HAS_MUTATION]->(m:Mutation {variant_class:'dr_variant'})
RETURN m.gene, m.aa_change, count(r) AS n
ORDER BY n DESC LIMIT 10""", language="cypher")

render_footer()
