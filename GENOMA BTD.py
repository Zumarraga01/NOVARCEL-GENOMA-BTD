import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import time
import gzip
import hashlib
import os
import re
from fpdf import FPDF
from fpdf.fonts import FontFace
from datetime import datetime
import pytz

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA v2 - BTD", page_icon="🧬", layout="wide")
st.title("ANALISIS DE GENOMA")
st.markdown("### Herramienta De Pre-Cribado De Hallazgos Secundarios ACMG SF v3.3")
st.info(
    "🧬 **Escenario principal de validación: Deficiencia de Biotinidasa (BTD)** — "
    "enfermedad autosómica recesiva tratable con biotina oral, ausente del tamizaje neonatal de Ecuador. "
    "Este módulo es exclusivo para **BTD + genes ACMG SF v3.3** (no incluye las enfermedades fundadoras locales)."
)
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")
st.markdown("---")

# --- 2. LISTA PURA ACMG SF v3.3 (GRCh38) — SOLO BTD Y GENES ACMG ---
ACMG_SF_GENES = {
    # ============ ESCENARIO PRINCIPAL ============
    "BTD": {
        "chr": "3", "start": 15601340, "end": 15722311,
        "inheritance": "AR",
        "pathology": "Deficiencia de Biotinidasa (BTD)",
        "treatment": "INICIAR BIOTINA ORAL 5-20 mg/dia (deficiencia profunda) o 5 mg/semana (parcial) + confirmacion enzimatica urgente",
        "note": "Gen con mayor frecuencia de portadores en ACMG SF v3.3 (~1/16). Ausente del TMN de Ecuador."
    },
    # ============ METABOLISMO ACMG SF ============
    "GAA": {
        "chr": "17", "start": 80101000, "end": 80119000,
        "inheritance": "AR",
        "pathology": "Enfermedad de Pompe",
        "treatment": "Terapia de reemplazo enzimatico"
    },
    "GLA": {
        "chr": "X", "start": 101398000, "end": 101408000,
        "inheritance": "XL",
        "pathology": "Enfermedad de Fabry",
        "treatment": "TRT / chaperona"
    },
    "OTC": {
        "chr": "X", "start": 38352000, "end": 38427000,
        "inheritance": "XL",
        "pathology": "Deficiencia de OTC (ciclo de la urea)",
        "treatment": "Restriccion proteica, arginina, benzoato"
    },
    # ============ CARDIOVASCULAR ACMG SF ============
    "LDLR": {
        "chr": "19", "start": 11000000, "end": 11044000,
        "inheritance": "AD",
        "pathology": "Hipercolesterolemia Familiar (LDLR)",
        "treatment": "Estatinas, PCSK9i"
    },
    "APOB": {
        "chr": "2", "start": 21000000, "end": 21044000,
        "inheritance": "AD",
        "pathology": "Hipercolesterolemia Familiar (APOB)",
        "treatment": "Estatinas, PCSK9i"
    },
    "PCSK9": {
        "chr": "1", "start": 55039000, "end": 55064000,
        "inheritance": "AD",
        "pathology": "Hipercolesterolemia Familiar (PCSK9)",
        "treatment": "Estatinas, PCSK9i"
    },
    "MYH7": {
        "chr": "14", "start": 23412000, "end": 23438000,
        "inheritance": "AD",
        "pathology": "Miocardiopatia hipertrofica (MYH7)",
        "treatment": "Betabloqueantes, evaluacion cardiologica"
    },
    "MYBPC3": {
        "chr": "11", "start": 47333000, "end": 47353000,
        "inheritance": "AD",
        "pathology": "Miocardiopatia hipertrofica (MYBPC3)",
        "treatment": "Betabloqueantes, evaluacion cardiologica"
    },
    # ============ CANCER HEREDITARIO ACMG SF ============
    "BRCA1": {
        "chr": "17", "start": 43044295, "end": 43170245,
        "inheritance": "AD",
        "pathology": "Cancer de mama/ovario hereditario (BRCA1)",
        "treatment": "Vigilancia intensiva, cirugia profilactica"
    },
    "BRCA2": {
        "chr": "13", "start": 32315086, "end": 32400268,
        "inheritance": "AD",
        "pathology": "Cancer de mama/ovario hereditario (BRCA2)",
        "treatment": "Vigilancia intensiva, cirugia profilactica"
    },
    "TP53": {
        "chr": "17", "start": 7661779, "end": 7687550,
        "inheritance": "AD",
        "pathology": "Sindrome de Li-Fraumeni (TP53)",
        "treatment": "Vigilancia oncologica intensiva"
    },
    "MLH1": {
        "chr": "3", "start": 36993350, "end": 37050846,
        "inheritance": "AD",
        "pathology": "Sindrome de Lynch (MLH1)",
        "treatment": "Vigilancia colonoscopica"
    },
    "MSH2": {
        "chr": "2", "start": 47403000, "end": 47500000,
        "inheritance": "AD",
        "pathology": "Sindrome de Lynch (MSH2)",
        "treatment": "Vigilancia colonoscopica"
    },
    "MSH6": {
        "chr": "2", "start": 47703000, "end": 47775000,
        "inheritance": "AD",
        "pathology": "Sindrome de Lynch (MSH6)",
        "treatment": "Vigilancia colonoscopica"
    },
    "APC": {
        "chr": "5", "start": 112707000, "end": 112846000,
        "inheritance": "AD",
        "pathology": "Poliposis adenomatosa familiar (APC)",
        "treatment": "Colectomia, vigilancia"
    },
}

# --- LÍMITES DE SEGURIDAD / RENDIMIENTO ---
MAX_FILE_MB = 500
MAX_LINEAS_VCF = 10_000_000
MAX_VARIANTES_POR_GEN = 50
FRECUENCIA_MAX = 0.05  # 5%
SOLO_PASS = False
API_EMAIL = "marcelozumarraga01@gmail.com"

# Mapa de cromosomas a accesiones RefSeq GRCh38 para consulta HGVS en ClinVar
REFSEQ_GRCH38 = {
    "1": "NC_000001.11", "2": "NC_000002.12", "3": "NC_000003.12",
    "4": "NC_000004.12", "5": "NC_000005.10", "6": "NC_000006.12",
    "7": "NC_000007.14", "8": "NC_000008.11", "9": "NC_000009.12",
    "10": "NC_000010.11", "11": "NC_000011.10", "12": "NC_000012.12",
    "13": "NC_000013.11", "14": "NC_000014.9", "15": "NC_000015.10",
    "16": "NC_000016.10", "17": "NC_000017.11", "18": "NC_000018.10",
    "19": "NC_000019.10", "20": "NC_000020.11", "21": "NC_000021.9",
    "22": "NC_000022.11", "X": "NC_000023.11", "Y": "NC_000024.10",
}

# --- 3. UTILIDADES PDF, HASH, ANONIMIZACIÓN Y GENOTIPO ---
def _sanitizar_pdf(texto):
    """Convierte cualquier texto a caracteres seguros para Latin-1 (Helvetica en fpdf2)."""
    if texto is None:
        return ""
    s = str(texto)
    reemplazos = {
        "\u2014": "-", "\u2013": "-",
        "\u2018": "'", "\u2019": "'",
        "\u201c": '"', "\u201d": '"',
        "\u2026": "...", "\u2022": "*", "\xa0": " ",
    }
    for k, v in reemplazos.items():
        s = s.replace(k, v)
    return s.encode("latin-1", "replace").decode("latin-1")

def hash_archivo(contenido_bytes):
    return hashlib.sha256(contenido_bytes).hexdigest()

def interpretar_gt(gt):
    gt_limpio = gt.strip().replace("|", "/") if gt else "."
    if gt_limpio == "1/1":
        return "Homocigoto afectado"
    if gt_limpio == "1":
        return "Hemicigoto afectado"
    if gt_limpio in ("0/1", "1/0"):
        return "Heterocigoto portador"
    if gt_limpio == "0/0":
        return "Sin variante"
    if gt_limpio == ".":
        return "No informado"
    return "No especificado"

def anonimizar_vcf(file_obj):
    """Mantiene columnas 1-8 + GT (anonimizado). Conserva ID (col 3) para rsID."""
    nombre = getattr(file_obj, "name", "").lower()
    if nombre.endswith(".gz"):
        f = gzip.open(file_obj, "rt", encoding="utf-8", errors="ignore")
    else:
        f = (line.decode("utf-8", errors="ignore") for line in file_obj)

    for line in f:
        if line.startswith("#"):
            yield line.strip()
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8:
            parts = re.split(r"\s+", line.strip())
        if len(parts) < 8:
            continue
        parts = [p.strip() for p in parts]

        gt = "."
        if len(parts) >= 10:
            keys = [k.strip() for k in parts[8].split(":")]
            vals = [v.strip() for v in parts[9].split(":")]
            if "GT" in keys:
                idx = keys.index("GT")
                if idx < len(vals):
                    gt = vals[idx]

        yield "\t".join(parts[:8] + [gt])

def extraer_af_info(info_field):
    for item in info_field.split(";"):
        if item.startswith("AF=") or item.startswith("CAF="):
            try:
                values = item.split("=")[1].split(",")
                return max(float(v) for v in values)
            except Exception:
                pass
    return None

def encontrar_gen(crom, pos):
    crom_limpio = str(crom).replace("chr", "").upper() if crom else ""
    try:
        pos_int = int(pos)
    except (ValueError, TypeError):
        return None, None
    for gen, info in ACMG_SF_GENES.items():
        if info["chr"].upper() == crom_limpio and info["start"] <= pos_int <= info["end"]:
            return gen, info
    return None, None

# --- 4. CLINVAR MEJORADO (rsID + HGVS GRCh38 + MyVariant.info + chrpos) ---
def _clasificar_texto(desc):
    d = (desc or "").lower()
    if not d or "no classification" in d:
        return None
    if "conflicting" in d:
        return "Clasificación conflictiva"
    if "likely pathogenic" in d:
        return "Probablemente patogénica"
    if "pathogenic" in d:
        return "Patogénica"
    if "likely benign" in d:
        return "Probablemente benigna"
    if "benign" in d:
        return "Benigna"
    if "uncertain" in d:
        return "Significado incierto"
    return desc

@st.cache_data(show_spinner=False, max_entries=1000)
def consultar_clinvar(cromosoma, posicion, ref, alt, vid=""):
    crom = str(cromosoma).replace("chr", "").upper()
    ref_u = str(ref).upper()
    alt_u = str(alt).upper()
    pos_str = str(posicion)
    vid_clean = str(vid).strip().lower()

    # 1) MyVariant.info por rsID o HGVS GRCh38
    try:
        q = vid_clean if vid_clean.startswith("rs") else f"chr{crom}:g.{pos_str}{ref_u}>{alt_u}"
        r = requests.get(
            "https://myvariant.info/v1/query",
            params={"q": q, "assembly": "hg38", "size": 3},
            timeout=10
        )
        if r.status_code == 200:
            hits = r.json().get("hits", [])
            for hit in hits:
                cv = hit.get("clinvar", {})
                desc = ""
                if isinstance(cv, dict):
                    germ = cv.get("germline", {})
                    if isinstance(germ, dict):
                        desc = germ.get("classification", "") or ""
                    if not desc:
                        desc = cv.get("germline_classification", "") or ""
                    if not desc and "rcv" in cv:
                        rcv = cv["rcv"]
                        if isinstance(rcv, list) and rcv:
                            desc = rcv[0].get("clinical_significance", "") or ""
                        elif isinstance(rcv, dict):
                            desc = rcv.get("clinical_significance", "") or ""
                clasif = _clasificar_texto(desc)
                if clasif:
                    return clasif, "MyVariant/ClinVar", 1
    except Exception:
        pass

    # 2) NCBI ClinVar E-utilities: rsID -> HGVS GRCh38 -> chrpos
    terms = []
    if vid_clean.startswith("rs"):
        terms.append(f"{vid_clean}[rs]")
    if crom in REFSEQ_GRCH38:
        terms.append(f"{REFSEQ_GRCH38[crom]}:g.{pos_str}{ref_u}>{alt_u}")
    terms.append(f"{crom}[chr] AND {pos_str}[chrpos]")

    for term in terms:
        try:
            r = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={
                    "db": "clinvar", "term": term, "retmode": "json",
                    "retmax": 5, "tool": "NovarcelGenoma2", "email": API_EMAIL
                },
                timeout=10
            )
            r.raise_for_status()
            data = r.json()
            count = int(data.get("esearchresult", {}).get("count", 0))
            if count == 0:
                continue
            ids = data["esearchresult"].get("idlist", [])
            if not ids:
                continue
            sr = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={
                    "db": "clinvar", "id": ",".join(ids[:5]), "retmode": "json",
                    "tool": "NovarcelGenoma2", "email": API_EMAIL
                },
                timeout=10
            )
            sr.raise_for_status()
            sdata = sr.json().get("result", {})
            for item_id in ids[:5]:
                res = sdata.get(item_id, {})
                germ = res.get("germline_classification", {}) or {}
                desc = germ.get("description", "") or ""
                review = germ.get("review_status", "") or ""
                if not desc:
                    cs = res.get("clinical_significance", {})
                    if isinstance(cs, dict):
                        desc = cs.get("description", "") or ""
                clasif = _clasificar_texto(desc)
                if clasif:
                    return clasif, review or "ClinVar", count
        except Exception:
            continue

    return "No reportada", "Sin datos", 0

# --- 5. LÓGICA DE REPORTE ACMG SF v3.3 ---
def evaluar_reporte(gen, info, variantes_clasificadas):
    if not variantes_clasificadas:
        return None

    p_lp = [
        v for v in variantes_clasificadas
        if v["clasificacion"] in ("Patogénica", "Probablemente patogénica")
    ]

    if info["inheritance"] == "AD":
        if len(p_lp) >= 1:
            return {
                "reportable": True,
                "tipo": "Hallazgo secundario reportable",
                "razon": f"Gen AD con {len(p_lp)} variante(s) P/LP",
                "variantes": p_lp,
            }

    elif info["inheritance"] == "AR":
        homocigotos = [v for v in p_lp if v["Genotipo"] == "Homocigoto afectado"]
        if homocigotos:
            return {
                "reportable": True,
                "tipo": "Hallazgo secundario reportable",
                "razon": "Gen AR con variante P/LP en homocigosis",
                "variantes": homocigotos,
            }
        if len(p_lp) >= 2:
            return {
                "reportable": True,
                "tipo": "Hallazgo secundario reportable",
                "razon": f"Gen AR con {len(p_lp)} variantes P/LP (heterocigoto compuesto)",
                "variantes": p_lp,
            }
        if len(p_lp) == 1:
            return {
                "reportable": False,
                "tipo": "Portador",
                "razon": "Gen AR con 1 variante P/LP (portador, no hallazgo secundario)",
                "variantes": p_lp,
            }

    elif info["inheritance"] == "XL":
        for v in p_lp:
            if v["Genotipo"] in ("Homocigoto afectado", "Hemicigoto afectado"):
                return {
                    "reportable": True,
                    "tipo": "Hallazgo secundario reportable",
                    "razon": "Gen XL con variante P/LP en hemicigoto/homocigoto",
                    "variantes": [v],
                }
        if len(p_lp) >= 2:
            return {
                "reportable": True,
                "tipo": "Hallazgo secundario reportable",
                "razon": f"Gen XL con {len(p_lp)} variantes P/LP",
                "variantes": p_lp,
            }

    return None

# --- 6. GENERADOR DE PDF ---
def generar_reporte_pdf(df_btd, df_otros, df_portadores, meta=None):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=12)
    pdf.add_page()

    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, _sanitizar_pdf("NOVARCEL GENOMA v2"), align="C", new_x="LMARGIN", new_y="NEXT")

    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, _sanitizar_pdf("Reporte de Hallazgos Secundarios ACMG SF v3.3"), align="C", new_x="LMARGIN", new_y="NEXT")

    pdf.set_font("helvetica", "B", 10)
    pdf.cell(
        0, 8,
        _sanitizar_pdf("Escenario principal: Deficiencia de Biotinidasa (BTD) - AR tratable"),
        align="C", new_x="LMARGIN", new_y="NEXT"
    )
    pdf.ln(3)

    zona_ecuador = pytz.timezone("America/Guayaquil")
    hora_ecuador = datetime.now(zona_ecuador).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_font("helvetica", "", 9)
    pdf.cell(0, 6, _sanitizar_pdf(f"Fecha de generacion: {hora_ecuador}"), new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 6, _sanitizar_pdf("Creado por Marcelo Zumarraga - Ecuador"), new_x="LMARGIN", new_y="NEXT")
    if meta:
        sha_corto = str(meta.get("sha256", "N/A"))
        pdf.cell(0, 6, _sanitizar_pdf(f"Hash SHA-256: {sha_corto[:32]}..."), new_x="LMARGIN", new_y="NEXT")
        pdf.cell(
            0, 6,
            _sanitizar_pdf(
                f"Variantes totales: {meta.get('total_variantes', 0)} | "
                f"En genes ACMG SF: {meta.get('en_acmg', 0)} | "
                f"Analizadas: {meta.get('analizadas', 0)}"
            ),
            new_x="LMARGIN", new_y="NEXT"
        )
    pdf.ln(4)

    # --- Sección 1: BTD ---
    pdf.set_font("helvetica", "B", 14)
    pdf.set_text_color(200, 0, 0)
    pdf.cell(
        0, 10,
        _sanitizar_pdf("1. DEFICIENCIA DE BIOTINIDASA (BTD) - ESCENARIO PRINCIPAL"),
        new_x="LMARGIN", new_y="NEXT"
    )
    pdf.set_text_color(0, 0, 0)

    if df_btd is not None and not df_btd.empty:
        pdf.set_font("helvetica", "", 9)
        pdf.cell(0, 6, _sanitizar_pdf(f"Se detectaron {len(df_btd)} variantes en el gen BTD:"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(
            headings_style=hs,
            text_align=("CENTER",) * 6,
            line_height=6,
            width=270,
            col_widths=(22, 24, 28, 42, 78, 76)
        ) as t:
            h = t.row()
            for x in ["Posicion", "Cambio", "Genotipo", "Clasificacion ClinVar", "Estado de reporte", "Accion clinica"]:
                h.cell(_sanitizar_pdf(x))
            for _, row in df_btd.iterrows():
                r = t.row()
                r.cell(_sanitizar_pdf(row.get("Posición", "")))
                r.cell(_sanitizar_pdf(row.get("Cambio", "")))
                r.cell(_sanitizar_pdf(row.get("Genotipo", "")))
                r.cell(_sanitizar_pdf(row.get("Clasificación", "")))
                r.cell(_sanitizar_pdf(row.get("Estado reporte", "")))
                r.cell(_sanitizar_pdf(row.get("Acción clínica", "")))
    else:
        pdf.set_font("helvetica", "I", 10)
        pdf.cell(0, 6, _sanitizar_pdf("No se detectaron variantes en el gen BTD."), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(7)

    # --- Sección 2: Otros genes ACMG SF ---
    pdf.set_font("helvetica", "B", 14)
    pdf.set_text_color(0, 86, 179)
    pdf.cell(
        0, 10,
        _sanitizar_pdf("2. HALLAZGOS SECUNDARIOS REPORTABLES - OTROS GENES ACMG SF v3.3"),
        new_x="LMARGIN", new_y="NEXT"
    )
    pdf.set_text_color(0, 0, 0)

    if df_otros is not None and not df_otros.empty:
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
        with pdf.table(
            headings_style=hs,
            text_align=("CENTER",) * 6,
            line_height=6,
            width=270,
            col_widths=(30, 25, 30, 30, 75, 80)
        ) as t:
            h = t.row()
            for x in ["Gen", "Posicion", "Cambio", "Genotipo", "Patologia", "Tratamiento"]:
                h.cell(_sanitizar_pdf(x))
            for _, row in df_otros.iterrows():
                r = t.row()
                r.cell(_sanitizar_pdf(row.get("Gen", "")))
                r.cell(_sanitizar_pdf(row.get("Posición", "")))
                r.cell(_sanitizar_pdf(row.get("Cambio", "")))
                r.cell(_sanitizar_pdf(row.get("Genotipo", "")))
                r.cell(_sanitizar_pdf(row.get("Patología", "")))
                r.cell(_sanitizar_pdf(row.get("Tratamiento", "")))
    else:
        pdf.set_font("helvetica", "I", 10)
        pdf.cell(0, 6, _sanitizar_pdf("No se detectaron otros hallazgos secundarios reportables."), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(7)

    # --- Sección 3: Portadores ---
    if df_portadores is not None and not df_portadores.empty:
        pdf.set_font("helvetica", "B", 14)
        pdf.cell(
            0, 10,
            _sanitizar_pdf("3. PORTADORES EN GENES RECESIVOS (no son hallazgos secundarios)"),
            new_x="LMARGIN", new_y="NEXT"
        )
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(120, 120, 120))
        with pdf.table(
            headings_style=hs,
            text_align=("CENTER",) * 5,
            line_height=6,
            width=270,
            col_widths=(30, 25, 30, 30, 155)
        ) as t:
            h = t.row()
            for x in ["Gen", "Posicion", "Cambio", "Genotipo", "Nota"]:
                h.cell(_sanitizar_pdf(x))
            for _, row in df_portadores.iterrows():
                r = t.row()
                r.cell(_sanitizar_pdf(row.get("Gen", "")))
                r.cell(_sanitizar_pdf(row.get("Posición", "")))
                r.cell(_sanitizar_pdf(row.get("Cambio", "")))
                r.cell(_sanitizar_pdf(row.get("Genotipo", "")))
                r.cell(_sanitizar_pdf(row.get("Nota", "")))
        pdf.ln(7)

    pdf.set_font("helvetica", "I", 8)
    pdf.cell(
        0, 10,
        _sanitizar_pdf("Reporte generado por NOVARCEL GENOMA v2. Prototipo en validacion. No reemplaza el diagnostico medico profesional."),
        align="C"
    )
    return bytes(pdf.output())

# --- 7. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio(
    "Selecciona el modo:",
    ["📂 Analizar Archivo VCF (BTD + ACMG SF)", "🔍 Buscar Gen (NCBI)"]
)

# --- 8. MODO VCF ---
if modo == "📂 Analizar Archivo VCF (BTD + ACMG SF)":
    st.subheader("Análisis de Archivo VCF — Hallazgos Secundarios ACMG SF v3.3")
    st.markdown("**Gen prioritario: BTD (Deficiencia de Biotinidasa) — AR tratable con biotina oral**")

    # Archivo de validación con variantes reales de BTD (rs28934601 homocigoto + rs13078881)
    with st.expander("🧪 Descargar archivo de validación BTD (VCF real con rsID ClinVar)"):
        st.caption(
            "Incluye BTD rs28934601 (c.1612C>T, p.Arg538Cys, homocigoto patogénico -> dispara alerta y biotina oral), "
            "BTD rs13078881 (c.1330G>C, p.Asp444His, heterocigoto) y variantes filtradas/control. "
            "NO incluye NAGLU, ATP7B ni GHR."
        )
        vcf_prueba = """##fileformat=VCFv4.2
##source=NOVARCEL_GENOMA_V2_VALIDACION_BTD_REAL
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_ANON
chr3\t15686701\trs28934601\tG\tA\t99\tPASS\tAF=0.0001\tGT\t1/1
chr3\t15686983\trs13078881\tC\tG\t99\tPASS\tAF=0.0150\tGT\t0/1
chr3\t15687010\t.\tA\tG\t99\tPASS\tAF=0.2500\tGT\t0/1
chr1\t1000000\t.\tA\tG\t99\tPASS\tAF=0.0010\tGT\t0/1
"""
        st.download_button(
            label="⬇️ Descargar VALIDACION_BTD.txt",
            data=vcf_prueba.encode("utf-8"),
            file_name="VALIDACION_BTD.txt",
            mime="text/plain"
        )

    uploaded_file = st.file_uploader(
        "Elige un archivo VCF (.vcf, .vcf.txt, .txt, .gz)",
        type=["vcf", "txt", "gz"]
    )

    if uploaded_file is not None:
        uploaded_file.seek(0, os.SEEK_END)
        size_mb = uploaded_file.tell() / (1024 * 1024)
        uploaded_file.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"El archivo supera el límite de {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
            st.stop()

        raw_bytes = uploaded_file.getvalue()
        sha256 = hash_archivo(raw_bytes)
        uploaded_file.seek(0)

        variantes_por_gen = {}
        total_variantes = 0
        total_en_acmg = 0

        for line in anonimizar_vcf(uploaded_file):
            if line.startswith("#"):
                continue
            total_variantes += 1
            if total_variantes > MAX_LINEAS_VCF:
                st.error("El archivo excede el número máximo de líneas permitido.")
                st.stop()

            parts = line.split("\t")
            if len(parts) < 8:
                continue
            if SOLO_PASS and parts[6].strip().upper() != "PASS":
                continue

            crom = parts[0].replace("chr", "")
            try:
                pos = int(parts[1])
            except ValueError:
                continue

            gen, info = encontrar_gen(crom, pos)
            if not gen:
                continue

            info_field = parts[7] if len(parts) > 7 else ""
            af = extraer_af_info(info_field)
            if af is not None and af > FRECUENCIA_MAX:
                continue

            total_en_acmg += 1
            vid = parts[2] if len(parts) > 2 else ""
            ref = parts[3]
            alt = parts[4]
            gt = parts[8] if len(parts) > 8 else "."

            variantes_por_gen.setdefault(gen, []).append({
                "Cromosoma": crom,
                "Posición": str(pos),
                "ID": vid,
                "Ref": ref,
                "Alt": alt,
                "GT": gt
            })

        st.success(
            f"✅ Procesadas **{total_variantes:,}** variantes totales | "
            f"**{total_en_acmg}** en genes ACMG SF v3.3 (filtro AF>{FRECUENCIA_MAX})"
        )

        if not variantes_por_gen:
            st.warning("No se detectaron variantes dentro de genes ACMG SF v3.3.")
        else:
            btd_encontradas = []
            otros_reportables = []
            portadores = []

            for gen, vars_gen in variantes_por_gen.items():
                info = ACMG_SF_GENES[gen]
                vars_a_analizar = vars_gen[:MAX_VARIANTES_POR_GEN]

                variantes_clasificadas = []
                progress_bar = st.progress(0)
                for i, v in enumerate(vars_a_analizar):
                    gt_texto = interpretar_gt(v["GT"])
                    clasificacion, review, count = consultar_clinvar(
                        v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"], v.get("ID", "")
                    )

                    variantes_clasificadas.append({
                        "Cromosoma": v["Cromosoma"],
                        "Posición": v["Posición"],
                        "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Genotipo": gt_texto,
                        "clasificacion": clasificacion,
                        "review": review,
                        "ID": v.get("ID", ""),
                        "gen": gen,
                        "patologia": info["pathology"],
                        "herencia": info["inheritance"],
                        "tratamiento": info.get("treatment", "N/A")
                    })
                    progress_bar.progress((i + 1) / len(vars_a_analizar))
                    time.sleep(0.05)

                evaluacion = evaluar_reporte(gen, info, variantes_clasificadas)

                if gen == "BTD":
                    es_rep = bool(evaluacion and evaluacion["reportable"])
                    homocig = any(v["Genotipo"] == "Homocigoto afectado" for v in variantes_clasificadas
                                  if v["clasificacion"] in ("Patogénica", "Probablemente patogénica"))
                    for v in variantes_clasificadas:
                        if es_rep:
                            if homocig:
                                estado_txt = "HALLAZGO SECUNDARIO REPORTABLE - HOMOCIGOTO P/LP EN BTD (DEFICIENCIA DE BIOTINIDASA)"
                            else:
                                estado_txt = "HALLAZGO SECUNDARIO REPORTABLE - HETEROCIGOTO COMPUESTO P/LP EN BTD (DEFICIENCIA DE BIOTINIDASA)"
                            accion_txt = info.get("treatment", "INICIAR BIOTINA ORAL + confirmacion enzimatica")
                        elif any(v["clasificacion"] in ("Patogénica", "Probablemente patogénica") for v in [v]):
                            estado_txt = "PORTADOR - NO REPORTABLE COMO HALLAZGO SECUNDARIO (requiere 2 P/LP o 1 homocigoto)"
                            accion_txt = "Consejo genetico de portador"
                        else:
                            estado_txt = "NO REPORTABLE - variante sin clasificacion patogenica en ClinVar"
                            accion_txt = "Sin accion clinica por esta variante"

                        btd_encontradas.append({
                            "Gen": "BTD",
                            "Posición": v["Posición"],
                            "Cambio": v["Cambio"],
                            "Genotipo": v["Genotipo"],
                            "Clasificación": v["clasificacion"],
                            "Estado reporte": estado_txt,
                            "Acción clínica": accion_txt
                        })
                elif evaluacion and evaluacion["reportable"]:
                    for v in evaluacion["variantes"]:
                        otros_reportables.append({
                            "Gen": gen,
                            "Posición": v["Posición"],
                            "Cambio": v["Cambio"],
                            "Genotipo": v["Genotipo"],
                            "Patología": info["pathology"],
                            "Tratamiento": info.get("treatment", "N/A")
                        })
                elif evaluacion and not evaluacion["reportable"]:
                    for v in evaluacion["variantes"]:
                        portadores.append({
                            "Gen": gen,
                            "Posición": v["Posición"],
                            "Cambio": v["Cambio"],
                            "Genotipo": v["Genotipo"],
                            "Nota": f"Portador de {info['pathology']} - {v['clasificacion']}"
                        })

            df_btd = pd.DataFrame(btd_encontradas) if btd_encontradas else None
            df_otros = pd.DataFrame(otros_reportables) if otros_reportables else None
            df_portadores = pd.DataFrame(portadores) if portadores else None

            st.markdown("### 🧬 1. DEFICIENCIA DE BIOTINIDASA (BTD) — ESCENARIO PRINCIPAL")
            if df_btd is not None and not df_btd.empty:
                st.dataframe(df_btd, use_container_width=True)
                reportables_btd = df_btd[df_btd["Estado reporte"].str.startswith("HALLAZGO SECUNDARIO REPORTABLE")]
                if not reportables_btd.empty:
                    st.error(
                        "🚨 **HALLAZGO SECUNDARIO REPORTABLE — DEFICIENCIA DE BIOTINIDASA (BTD) IDENTIFICADA**. "
                        "Acción clínica: **INICIAR BIOTINA ORAL 5-20 mg/día (deficiencia profunda) o 5 mg/semana (parcial) "
                        "+ confirmación enzimática urgente**."
                    )
                else:
                    st.warning(
                        "Se detectaron variantes en BTD pero no cumplen la regla AR "
                        "(2 P/LP o 1 homocigoto P/LP). Se reporta como portador / no reportable."
                    )
            else:
                st.info("No se detectaron variantes en el gen BTD.")

            st.markdown("### 🎯 2. HALLAZGOS SECUNDARIOS REPORTABLES — OTROS GENES ACMG SF v3.3")
            if df_otros is not None and not df_otros.empty:
                st.dataframe(df_otros, use_container_width=True)
            else:
                st.info("No se detectaron otros hallazgos secundarios reportables.")

            if df_portadores is not None and not df_portadores.empty:
                with st.expander(f"👥 3. Portadores en genes recesivos ({len(df_portadores)}) — no son hallazgos secundarios"):
                    st.dataframe(df_portadores, use_container_width=True)

            meta = {
                "sha256": sha256,
                "total_variantes": total_variantes,
                "en_acmg": total_en_acmg,
                "analizadas": sum(len(v) for v in variantes_por_gen.values())
            }
            pdf_bytes = generar_reporte_pdf(df_btd, df_otros, df_portadores, meta=meta)
            st.download_button(
                label="📄 Descargar Reporte Médico (PDF)",
                data=pdf_bytes,
                file_name=f"reporte_novarcel_v2_{datetime.now().strftime('%Y%m%d')}.pdf",
                mime="application/pdf"
            )

# --- 9. MODO BUSCAR GEN ---
elif modo == "🔍 Buscar Gen (NCBI)":
    st.subheader("Búsqueda de Genes en Base de Datos Clínica")
    gen = st.text_input("Ingresa un gen (ej. BTD, GAA, BRCA1):", "").strip().upper()
    if st.button("Analizar Gen"):
        if gen:
            with st.spinner("Conectando con NCBI ClinVar..."):
                url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                params = {"db": "clinvar", "term": f"{gen}[gene]", "retmax": 10, "retmode": "xml"}
                try:
                    r = requests.get(url, params=params, timeout=10)
                    r.raise_for_status()
                    root = ET.fromstring(r.content)
                    count = int(root.find(".//Count").text)
                    if count > 0:
                        st.success(f"Se encontraron **{count}** registros clínicos para **{gen}**.")
                except Exception:
                    st.error("No se pudo consultar NCBI ClinVar.")

            if gen in ACMG_SF_GENES:
                info = ACMG_SF_GENES[gen]
                st.info(
                    f"**{gen}** está en ACMG SF v3.3 — "
                    f"{info['pathology']} ({info['inheritance']}). "
                    f"Tratamiento: {info.get('treatment', 'N/A')}"
                )

# --- 10. VISOR IGV ---
st.markdown("---")
st.subheader("Visor Genómico (IGV.js) — BTD por defecto")
gen_visor = st.text_input("Buscar gen en el visor:", "BTD").upper()

if not re.fullmatch(r"[A-Za-z0-9_:\-]{1,50}", gen_visor):
    st.warning("Locus no válido para el visor.")
    gen_visor = "BTD"

if gen_visor in ACMG_SF_GENES:
    info = ACMG_SF_GENES[gen_visor]
    locus = f"chr{info['chr']}:{info['start']}-{info['end']}"
else:
    locus = gen_visor

igv_html = f"""
<div id="igv-container" style="height: 400px; border: 1px solid #ccc;"></div>
<script src="https://cdn.jsdelivr.net/npm/igv@3.0.8/dist/igv.min.js"></script>
<script>
    var options = {{ genome: "hg38", locus: "{locus}", showNavigation: true, showRuler: true }};
    var igvDiv = document.getElementById("igv-container");
    igv.createBrowser(igvDiv, options);
</script>
"""
components.html(igv_html, height=450)

st.markdown("---")
st.caption("Marcelo Zumarraga - Ecuador | NOVARCEL GENOMA v2 — Enfoque BTD + ACMG SF v3.3")
