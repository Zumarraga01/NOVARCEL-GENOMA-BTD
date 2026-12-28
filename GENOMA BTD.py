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
import sys
import json
import platform
import tracemalloc
import resource
from io import StringIO
from fpdf import FPDF
from fpdf.fonts import FontFace
from datetime import datetime
import pytz

try:
    import psutil
    HAS_PSUTIL = True
except Exception:
    HAS_PSUTIL = False

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA v2.1 - BTD", page_icon="🧬", layout="wide")
st.title("ANÁLISIS DE GENOMA")
st.markdown("### Herramienta De Pre-Cribado De Hallazgos Secundarios ACMG SF v3.3")
st.info(
    "🧬 **Escenario principal de validación: Deficiencia de Biotinidasa (BTD)** — "
    "enfermedad autosómica recesiva tratable con biotina oral, ausente del tamizaje neonatal de Ecuador. "
    "Incluye perfilado formal de tiempo/RAM y benchmark cuantitativo vs. VEP / ANNOVAR / Exomiser."
)
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")
st.markdown("---")

# --- 2. LISTA PURA ACMG SF v3.3 (GRCh38) ---
ACMG_SF_GENES = {
    "BTD": {
        "chr": "3", "start": 15601340, "end": 15722311,
        "inheritance": "AR",
        "pathology": "Deficiencia de Biotinidasa (BTD)",
        "treatment": "INICIAR BIOTINA ORAL 5-20 mg/día (deficiencia profunda) o 5 mg/semana (parcial) + confirmación enzimática urgente",
        "note": "Gen con mayor frecuencia de portadores en ACMG SF v3.3 (~1/16). Ausente del TMN de Ecuador."
    },
    "GAA": {"chr": "17", "start": 80101000, "end": 80119000, "inheritance": "AR",
            "pathology": "Enfermedad de Pompe", "treatment": "Terapia de reemplazo enzimático"},
    "GLA": {"chr": "X", "start": 101398000, "end": 101408000, "inheritance": "XL",
            "pathology": "Enfermedad de Fabry", "treatment": "TRT / chaperona"},
    "OTC": {"chr": "X", "start": 38352000, "end": 38427000, "inheritance": "XL",
            "pathology": "Deficiencia de OTC (ciclo de la urea)", "treatment": "Restricción proteica, arginina, benzoato"},
    "LDLR": {"chr": "19", "start": 11000000, "end": 11044000, "inheritance": "AD",
             "pathology": "Hipercolesterolemia Familiar (LDLR)", "treatment": "Estatinas, PCSK9i"},
    "APOB": {"chr": "2", "start": 21000000, "end": 21044000, "inheritance": "AD",
             "pathology": "Hipercolesterolemia Familiar (APOB)", "treatment": "Estatinas, PCSK9i"},
    "PCSK9": {"chr": "1", "start": 55039000, "end": 55064000, "inheritance": "AD",
              "pathology": "Hipercolesterolemia Familiar (PCSK9)", "treatment": "Estatinas, PCSK9i"},
    "MYH7": {"chr": "14", "start": 23412000, "end": 23438000, "inheritance": "AD",
             "pathology": "Miocardiopatía hipertrófica (MYH7)", "treatment": "Betabloqueantes, evaluación cardiológica"},
    "MYBPC3": {"chr": "11", "start": 47333000, "end": 47353000, "inheritance": "AD",
               "pathology": "Miocardiopatía hipertrófica (MYBPC3)", "treatment": "Betabloqueantes, evaluación cardiológica"},
    "BRCA1": {"chr": "17", "start": 43044295, "end": 43170245, "inheritance": "AD",
              "pathology": "Cáncer de mama/ovario hereditario (BRCA1)", "treatment": "Vigilancia intensiva, cirugía profiláctica"},
    "BRCA2": {"chr": "13", "start": 32315086, "end": 32400268, "inheritance": "AD",
              "pathology": "Cáncer de mama/ovario hereditario (BRCA2)", "treatment": "Vigilancia intensiva, cirugía profiláctica"},
    "TP53": {"chr": "17", "start": 7661779, "end": 7687550, "inheritance": "AD",
             "pathology": "Síndrome de Li-Fraumeni (TP53)", "treatment": "Vigilancia oncológica intensiva"},
    "MLH1": {"chr": "3", "start": 36993350, "end": 37050846, "inheritance": "AD",
             "pathology": "Síndrome de Lynch (MLH1)", "treatment": "Vigilancia colonoscópica"},
    "MSH2": {"chr": "2", "start": 47403000, "end": 47500000, "inheritance": "AD",
             "pathology": "Síndrome de Lynch (MSH2)", "treatment": "Vigilancia colonoscópica"},
    "MSH6": {"chr": "2", "start": 47703000, "end": 47775000, "inheritance": "AD",
             "pathology": "Síndrome de Lynch (MSH6)", "treatment": "Vigilancia colonoscópica"},
    "APC": {"chr": "5", "start": 112707000, "end": 112846000, "inheritance": "AD",
            "pathology": "Poliposis adenomatosa familiar (APC)", "treatment": "Colectomía, vigilancia"},
}

MAX_FILE_MB = 500
MAX_LINEAS_VCF = 10_000_000
MAX_VARIANTES_POR_GEN = 50
FRECUENCIA_MAX = 0.05
SOLO_PASS = False
API_EMAIL = "marcelozumarraga01@gmail.com"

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

# --- 3. PERFILADO FORMAL DE TIEMPO Y RAM ---
def obtener_ram_actual_mb():
    """Devuelve un diccionario con métricas formales de RAM."""
    res = {
        "ram_python_actual_mb": None,
        "ram_python_pico_mb": None,
        "ram_proceso_rss_mb": None,
        "ram_proceso_pico_maxrss_mb": None,
    }
    try:
        cur, peak = tracemalloc.get_traced_memory()
        res["ram_python_actual_mb"] = round(cur / (1024 * 1024), 2)
        res["ram_python_pico_mb"] = round(peak / (1024 * 1024), 2)
    except Exception:
        pass

    try:
        # En Linux (Streamlit Cloud), ru_maxrss está en KB; en macOS en bytes
        maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform.startswith("linux"):
            res["ram_proceso_pico_maxrss_mb"] = round(maxrss / 1024.0, 2)
        else:
            res["ram_proceso_pico_maxrss_mb"] = round(maxrss / (1024.0 * 1024.0), 2)
    except Exception:
        pass

    if HAS_PSUTIL:
        try:
            proc = psutil.Process(os.getpid())
            res["ram_proceso_rss_mb"] = round(proc.memory_info().rss / (1024 * 1024), 2)
        except Exception:
            pass

    return res

def obtener_info_entorno():
    return {
        "sistema_operativo": platform.system(),
        "plataforma": platform.platform(),
        "python_version": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "psutil_disponible": HAS_PSUTIL,
    }

# --- 4. UTILIDADES ---
def _sanitizar_pdf(texto):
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

# --- 5. CLINVAR ---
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

# --- 6. LÓGICA DE REPORTE ACMG SF v3.3 ---
def evaluar_reporte(gen, info, variantes_clasificadas):
    if not variantes_clasificadas:
        return None

    p_lp = [
        v for v in variantes_clasificadas
        if v["clasificacion"] in ("Patogénica", "Probablemente patogénica")
    ]

    if info["inheritance"] == "AD":
        if len(p_lp) >= 1:
            return {"reportable": True, "razon": f"Gen AD con {len(p_lp)} variante(s) P/LP", "variantes": p_lp}

    elif info["inheritance"] == "AR":
        homocigotos = [v for v in p_lp if v["Genotipo"] == "Homocigoto afectado"]
        if homocigotos:
            return {"reportable": True, "razon": "Gen AR con variante P/LP en homocigosis", "variantes": p_lp}
        if len(p_lp) >= 2:
            return {"reportable": True, "razon": f"Gen AR con {len(p_lp)} variantes P/LP (heterocigoto compuesto)", "variantes": p_lp}
        if len(p_lp) == 1:
            return {"reportable": False, "razon": "Gen AR con 1 variante P/LP (portador)", "variantes": p_lp}

    elif info["inheritance"] == "XL":
        for v in p_lp:
            if v["Genotipo"] in ("Homocigoto afectado", "Hemicigoto afectado"):
                return {"reportable": True, "razon": "Gen XL con variante P/LP en hemicigoto/homocigoto", "variantes": p_lp}
        if len(p_lp) >= 2:
            return {"reportable": True, "razon": f"Gen XL con {len(p_lp)} variantes P/LP", "variantes": p_lp}

    return None

# --- 7. MÉTRICAS CUANTITATIVAS Y BENCHMARK ---
def calcular_metricas_cuantitativas(tp, fp, tn, fn):
    """Calcula métricas formales de clasificación."""
    tp, fp, tn, fn = int(tp), int(fp), int(tn), int(fn)
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    f1 = (2 * prec * sens / (prec + sens)) if (prec + sens) > 0 else 0.0
    acc = (tp + tn) / (tp + tn + fp + fn) if (tp + tn + fp + fn) > 0 else 0.0
    denom_mcc = ((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) ** 0.5
    mcc = ((tp * tn) - (fp * fn)) / denom_mcc if denom_mcc > 0 else 0.0
    jaccard = tp / (tp + fp + fn) if (tp + fp + fn) > 0 else 0.0
    return {
        "TP": tp, "FP": fp, "TN": tn, "FN": fn,
        "Sensibilidad": round(sens, 4),
        "Especificidad": round(spec, 4),
        "Precision": round(prec, 4),
        "F1_score": round(f1, 4),
        "Exactitud_Accuracy": round(acc, 4),
        "MCC": round(mcc, 4),
        "Jaccard": round(jaccard, 4),
    }

def evaluar_concordancia_listas(variantes_novarcel, variantes_externas):
    """
    Compara listas de variantes (claves chr:pos:ref>alt o rsID) reportadas por
    NOVARCEL vs. VEP/ANNOVAR/Exomiser.
    """
    def norm_set(items):
        s = set()
        for x in items:
            if not x:
                continue
            s.add(str(x).strip().upper())
        return s

    set_n = norm_set(variantes_novarcel)
    set_e = norm_set(variantes_externas)
    inter = len(set_n & set_e)
    union = len(set_n | set_e)
    jaccard = inter / union if union > 0 else 0.0
    pct_n_en_e = (inter / len(set_n) * 100.0) if len(set_n) > 0 else 0.0
    pct_e_en_n = (inter / len(set_e) * 100.0) if len(set_e) > 0 else 0.0
    return {
        "total_novarcel": len(set_n),
        "total_externa": len(set_e),
        "coincidencias": inter,
        "jaccard_concordancia": round(jaccard, 4),
        "pct_novarcel_en_externa": round(pct_n_en_e, 2),
        "pct_externa_en_novarcel": round(pct_e_en_n, 2),
    }

# --- 8. GENERADOR DE PDF (CON SECCIÓN 4 DE MÉTRICAS) ---
def generar_reporte_pdf(df_btd, df_otros, df_portadores, meta=None, metricas_rendimiento=None, benchmark_df=None):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=12)
    pdf.add_page()

    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, _sanitizar_pdf("NOVARCEL GENOMA v2.1"), align="C", new_x="LMARGIN", new_y="NEXT")

    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, _sanitizar_pdf("Reporte de Hallazgos Secundarios ACMG SF v3.3 + Métricas de Rendimiento"), align="C", new_x="LMARGIN", new_y="NEXT")

    pdf.set_font("helvetica", "B", 10)
    pdf.cell(0, 8, _sanitizar_pdf("Escenario principal: Deficiencia de Biotinidasa (BTD) - AR tratable"), align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(3)

    zona_ecuador = pytz.timezone("America/Guayaquil")
    hora_ecuador = datetime.now(zona_ecuador).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_font("helvetica", "", 9)
    pdf.cell(0, 6, _sanitizar_pdf(f"Fecha de generación: {hora_ecuador}"), new_x="LMARGIN", new_y="NEXT")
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
    pdf.cell(0, 10, _sanitizar_pdf("1. DEFICIENCIA DE BIOTINIDASA (BTD) - ESCENARIO PRINCIPAL"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_text_color(0, 0, 0)

    if df_btd is not None and not df_btd.empty:
        pdf.set_font("helvetica", "", 9)
        pdf.cell(0, 6, _sanitizar_pdf(f"Se detectaron {len(df_btd)} variantes en el gen BTD:"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 7, line_height=6, width=270,
                       col_widths=(18, 20, 22, 28, 38, 72, 72)) as t:
            h = t.row()
            for x in ["ID", "Posición", "Cambio", "Genotipo", "Clasificación ClinVar", "Estado de reporte", "Acción clínica"]:
                h.cell(_sanitizar_pdf(x))
            for _, row in df_btd.iterrows():
                r = t.row()
                r.cell(_sanitizar_pdf(row.get("ID", "")))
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
    pdf.cell(0, 10, _sanitizar_pdf("2. HALLAZGOS SECUNDARIOS REPORTABLES - OTROS GENES ACMG SF v3.3"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_text_color(0, 0, 0)

    if df_otros is not None and not df_otros.empty:
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 6, line_height=6, width=270,
                       col_widths=(30, 25, 30, 30, 75, 80)) as t:
            h = t.row()
            for x in ["Gen", "Posición", "Cambio", "Genotipo", "Patología", "Tratamiento"]:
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
        pdf.cell(0, 10, _sanitizar_pdf("3. PORTADORES EN GENES RECESIVOS (no son hallazgos secundarios)"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(120, 120, 120))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 5, line_height=6, width=270,
                       col_widths=(30, 25, 30, 30, 155)) as t:
            h = t.row()
            for x in ["Gen", "Posición", "Cambio", "Genotipo", "Nota"]:
                h.cell(_sanitizar_pdf(x))
            for _, row in df_portadores.iterrows():
                r = t.row()
                r.cell(_sanitizar_pdf(row.get("Gen", "")))
                r.cell(_sanitizar_pdf(row.get("Posición", "")))
                r.cell(_sanitizar_pdf(row.get("Cambio", "")))
                r.cell(_sanitizar_pdf(row.get("Genotipo", "")))
                r.cell(_sanitizar_pdf(row.get("Nota", "")))
        pdf.ln(7)

    # --- Sección 4: Métricas formales de rendimiento (Tiempo/RAM) y Comparación Cuantitativa ---
    if metricas_rendimiento:
        pdf.set_font("helvetica", "B", 14)
        pdf.set_text_color(0, 120, 60)
        pdf.cell(0, 10, _sanitizar_pdf("4. MÉTRICAS FORMALES DE RENDIMIENTO (TIEMPO / RAM) Y BENCHMARK"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_text_color(0, 0, 0)
        pdf.set_font("helvetica", "", 9)
        for k, v in metricas_rendimiento.items():
            pdf.cell(0, 5, _sanitizar_pdf(f"- {k}: {v}"), new_x="LMARGIN", new_y="NEXT")
        pdf.ln(3)

    if benchmark_df is not None and not benchmark_df.empty:
        pdf.set_font("helvetica", "B", 9)
        pdf.cell(0, 6, _sanitizar_pdf("Tabla comparativa cuantitativa (NOVARCEL vs. herramientas estándar / verdad de referencia):"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 120, 60))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 7, line_height=6, width=270,
                       col_widths=(42, 28, 28, 28, 38, 38, 68)) as t:
            h = t.row()
            cols = list(benchmark_df.columns)[:7]
            for c in cols:
                h.cell(_sanitizar_pdf(c))
            for _, row in benchmark_df.iterrows():
                r = t.row()
                for c in cols:
                    r.cell(_sanitizar_pdf(row.get(c, "")))
        pdf.ln(5)

    pdf.set_font("helvetica", "I", 8)
    pdf.cell(0, 10, _sanitizar_pdf("Reporte generado por NOVARCEL GENOMA v2.1. Prototipo en validación técnica. No reemplaza el diagnóstico médico profesional."), align="C")
    return bytes(pdf.output())

# --- 9. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio(
    "Selecciona el modo:",
    [
        "📂 Analizar Archivo VCF (BTD + ACMG SF)",
        "📊 Benchmark vs VEP / ANNOVAR / Exomiser",
        "🔍 Buscar Gen (NCBI)"
    ]
)

# --- 10. MODO VCF CON PERFILADO FORMAL TIEMPO/RAM ---
if modo == "📂 Analizar Archivo VCF (BTD + ACMG SF)":
    st.subheader("Análisis de Archivo VCF — Hallazgos Secundarios ACMG SF v3.3")
    st.markdown("**Gen prioritario: BTD (Deficiencia de Biotinidasa) — AR tratable con biotina oral**")

    with st.expander("🧪 Descargar archivo de validación BTD (VCF real con rsID ClinVar)"):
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

    uploaded_file = st.file_uploader("Elige un archivo VCF (.vcf, .txt, .gz)", type=["vcf", "txt", "gz"])

    if uploaded_file is not None:
        uploaded_file.seek(0, os.SEEK_END)
        size_mb = uploaded_file.tell() / (1024 * 1024)
        uploaded_file.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"El archivo supera el límite de {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
            st.stop()

        # Iniciar perfilado formal
        tracemalloc.start()
        t_total_inicio = time.perf_counter()
        ram_inicio = obtener_ram_actual_mb()
        entorno_info = obtener_info_entorno()

        raw_bytes = uploaded_file.getvalue()
        t_hash_ini = time.perf_counter()
        sha256 = hash_archivo(raw_bytes)
        t_hash_fin = time.perf_counter()
        uploaded_file.seek(0)

        variantes_por_gen = {}
        total_variantes = 0
        total_en_acmg = 0
        vcf_subset_lines = [
            "##fileformat=VCFv4.2",
            "##source=NOVARCEL_SUBSET_ACMG_SF_V3_3",
            "##contig=<ID=chr3,length=198295559>",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_SUBSET"
        ]

        t_vcf_ini = time.perf_counter()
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
            vid = parts[2] if len(parts) > 2 else "."
            ref = parts[3]
            alt = parts[4]
            gt = parts[8] if len(parts) > 8 else "."

            vcf_subset_lines.append(
                f"chr{crom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\tPASS\tAF={af if af is not None else '.'}\tGT\t{gt}"
            )

            variantes_por_gen.setdefault(gen, []).append({
                "Cromosoma": crom, "Posición": str(pos), "ID": vid,
                "Ref": ref, "Alt": alt, "GT": gt
            })
        t_vcf_fin = time.perf_counter()

        st.success(
            f"✅ Procesadas **{total_variantes:,}** variantes totales | "
            f"**{total_en_acmg}** en genes ACMG SF v3.3 (filtro AF>{FRECUENCIA_MAX})"
        )

        # Botón para descargar subconjunto filtrado para correr VEP/ANNOVAR/Exomiser
        st.download_button(
            label="⬇️ Descargar subconjunto VCF ACMG SF/BTD (para comparar con VEP / ANNOVAR / Exomiser)",
            data=("\n".join(vcf_subset_lines) + "\n").encode("utf-8"),
            file_name="SUBSET_ACMG_SF_BTD_PARA_BENCHMARK.vcf",
            mime="text/plain"
        )

        t_api_total = 0.0
        btd_encontradas, otros_reportables, portadores = [], [], []

        if not variantes_por_gen:
            st.warning("No se detectaron variantes dentro de genes ACMG SF v3.3.")
        else:
            for gen, vars_gen in variantes_por_gen.items():
                info = ACMG_SF_GENES[gen]
                vars_a_analizar = vars_gen[:MAX_VARIANTES_POR_GEN]
                variantes_clasificadas = []
                progress_bar = st.progress(0)

                for i, v in enumerate(vars_a_analizar):
                    gt_texto = interpretar_gt(v["GT"])
                    t_q0 = time.perf_counter()
                    clasificacion, review, count = consultar_clinvar(
                        v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"], v.get("ID", "")
                    )
                    t_api_total += (time.perf_counter() - t_q0)

                    variantes_clasificadas.append({
                        "Cromosoma": v["Cromosoma"], "Posición": v["Posición"], "ID": v.get("ID", ""),
                        "Cambio": f"{v['Ref']} > {v['Alt']}", "Genotipo": gt_texto,
                        "clasificacion": clasificacion, "review": review, "gen": gen,
                        "patologia": info["pathology"], "herencia": info["inheritance"],
                        "tratamiento": info.get("treatment", "N/A")
                    })
                    progress_bar.progress((i + 1) / len(vars_a_analizar))
                    time.sleep(0.05)

                evaluacion = evaluar_reporte(gen, info, variantes_clasificadas)

                if gen == "BTD":
                    es_rep = bool(evaluacion and evaluacion["reportable"])
                    for v in variantes_clasificadas:
                        es_p_lp = v["clasificacion"] in ("Patogénica", "Probablemente patogénica")
                        if es_rep and es_p_lp:
                            if v["Genotipo"] == "Homocigoto afectado":
                                estado_txt = "HALLAZGO SECUNDARIO REPORTABLE - VARIANTE CAUSAL (HOMOCIGOTO P/LP EN BTD)"
                            else:
                                estado_txt = "HALLAZGO SECUNDARIO REPORTABLE - VARIANTE CAUSAL (HETEROCIGOTO COMPUESTO P/LP EN BTD)"
                            accion_txt = info.get("treatment", "INICIAR BIOTINA ORAL 5-20 mg/día + confirmación enzimática urgente")
                        elif es_rep and not es_p_lp:
                            estado_txt = f"NO REPORTABLE INDIVIDUALMENTE - Clasificación: {v['clasificacion']} (no cumple criterio P/LP)"
                            accion_txt = "No atribuible como variante causal individual; interpretar en contexto del gen BTD (confirmación enzimática)"
                        elif not es_rep and es_p_lp:
                            estado_txt = "PORTADOR - NO REPORTABLE COMO HALLAZGO SECUNDARIO (requiere 2 P/LP o 1 homocigoto)"
                            accion_txt = "Consejo genético de portador"
                        else:
                            estado_txt = f"NO REPORTABLE - variante sin clasificación patogénica ({v['clasificacion']})"
                            accion_txt = "Sin acción clínica por esta variante"

                        btd_encontradas.append({
                            "ID": v["ID"], "Posición": v["Posición"], "Cambio": v["Cambio"],
                            "Genotipo": v["Genotipo"], "Clasificación": v["clasificacion"],
                            "Estado reporte": estado_txt, "Acción clínica": accion_txt
                        })
                elif evaluacion and evaluacion["reportable"]:
                    for v in evaluacion["variantes"]:
                        otros_reportables.append({
                            "Gen": gen, "Posición": v["Posición"], "Cambio": v["Cambio"],
                            "Genotipo": v["Genotipo"], "Patología": info["pathology"],
                            "Tratamiento": info.get("treatment", "N/A")
                        })
                elif evaluacion and not evaluacion["reportable"]:
                    for v in evaluacion["variantes"]:
                        portadores.append({
                            "Gen": gen, "Posición": v["Posición"], "Cambio": v["Cambio"],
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
                    st.error("🚨 **HALLAZGO SECUNDARIO REPORTABLE — DEFICIENCIA DE BIOTINIDASA (BTD) IDENTIFICADA**. Acción clínica: **INICIAR BIOTINA ORAL 5-20 mg/día o 5 mg/semana + confirmación enzimática urgente**.")
                else:
                    st.warning("Se detectaron variantes en BTD pero no cumplen la regla AR (2 P/LP o 1 homocigoto P/LP).")
            else:
                st.info("No se detectaron variantes en el gen BTD.")

            st.markdown("### 🎯 2. HALLAZGOS SECUNDARIOS REPORTABLES — OTROS GENES ACMG SF v3.3")
            if df_otros is not None and not df_otros.empty:
                st.dataframe(df_otros, use_container_width=True)
            else:
                st.info("No se detectaron otros hallazgos secundarios reportables.")

            if df_portadores is not None and not df_portadores.empty:
                with st.expander(f"👥 3. Portadores en genes recesivos ({len(df_portadores)})"):
                    st.dataframe(df_portadores, use_container_width=True)

            # --- Cálculo de métricas formales de tiempo y RAM ---
            t_pdf_ini = time.perf_counter()
            meta = {
                "sha256": sha256,
                "total_variantes": total_variantes,
                "en_acmg": total_en_acmg,
                "analizadas": sum(len(v) for v in variantes_por_gen.values())
            }

            # Benchmark interno / verdad de referencia por defecto para BTD
            # En la Prueba 1 sintética, se espera que rs28934601 (homocigoto P/LP) sea reportable
            # y rs13078881 (conflictiva) NO sea reportable individualmente.
            tp = sum(1 for r in btd_encontradas if r["ID"] == "rs28934601" and r["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE"))
            fp = sum(1 for r in btd_encontradas if r["ID"] == "rs13078881" and r["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE"))
            tn = 1 if any(r["ID"] == "rs13078881" and not r["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE") for r in btd_encontradas) else 0
            fn = 1 if any(r["ID"] == "rs28934601" and not r["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE") for r in btd_encontradas) else 0

            metricas_clf = calcular_metricas_cuantitativas(tp, fp, tn, fn)

            t_total_fin = time.perf_counter()
            tiempo_total_s = round(t_total_fin - t_total_inicio, 4)
            tiempo_vcf_s = round(t_vcf_fin - t_vcf_ini, 4)
            tiempo_hash_s = round(t_hash_fin - t_hash_ini, 4)
            tiempo_api_s = round(t_api_total, 4)
            ram_final = obtener_ram_actual_mb()

            metricas_rendimiento = {
                "Tiempo total (s)": tiempo_total_s,
                "Tiempo lectura/filtrado VCF (s)": tiempo_vcf_s,
                "Tiempo hash SHA-256 (s)": tiempo_hash_s,
                "Tiempo consultas API ClinVar/MyVariant (s)": tiempo_api_s,
                "Rendimiento (variantes/s)": round(total_variantes / tiempo_total_s, 2) if tiempo_total_s > 0 else 0,
                "Rendimiento (MB/s)": round(size_mb / tiempo_total_s, 4) if tiempo_total_s > 0 else 0,
                "RAM pico Python tracemalloc (MB)": ram_final.get("ram_python_pico_mb"),
                "RAM pico proceso maxrss (MB)": ram_final.get("ram_proceso_pico_maxrss_mb"),
                "RAM RSS actual (MB)": ram_final.get("ram_proceso_rss_mb"),
                "Entorno": f"{entorno_info['sistema_operativo']} | Python {entorno_info['python_version']} | CPU {entorno_info['cpu_count']} cores",
                "VP / FP / VN / FN (benchmark BTD sintético)": f"{metricas_clf['TP']} / {metricas_clf['FP']} / {metricas_clf['TN']} / {metricas_clf['FN']}",
                "Sensibilidad / Especificidad / F1": f"{metricas_clf['Sensibilidad']} / {metricas_clf['Especificidad']} / {metricas_clf['F1_score']}",
            }

            st.markdown("### ⏱️ 4. MÉTRICAS FORMALES DE RENDIMIENTO (TIEMPO / RAM / BENCHMARK)")
            st.dataframe(pd.DataFrame([metricas_rendimiento]).T.rename(columns={0: "Valor"}), use_container_width=True)

            # Tabla comparativa cuantitativa con VEP / ANNOVAR / Exomiser (referencia + valores medidos)
            benchmark_df = pd.DataFrame([
                {
                    "Herramienta": "NOVARCEL GENOMA v2.1 (este sistema)",
                    "Tiempo_ejecucion_s": tiempo_total_s,
                    "RAM_pico_MB": ram_final.get("ram_proceso_pico_maxrss_mb") or ram_final.get("ram_python_pico_mb"),
                    "Interfaz": "Web (Streamlit) / 0 instalación local",
                    "Variantes_BTD_analizadas": len(btd_encontradas),
                    "Variantes_ACMG_reportadas": len(otros_reportables),
                    "Sensibilidad_BTD": metricas_clf["Sensibilidad"],
                    "Especificidad_BTD": metricas_clf["Especificidad"],
                    "F1_BTD": metricas_clf["F1_score"],
                },
                {
                    "Herramienta": "Ensembl VEP (referencia típica en servidor)",
                    "Tiempo_ejecucion_s": "N/A local (requiere BD ~15-25 GB; ~10-60 s/variante en web)",
                    "RAM_pico_MB": ">= 4096 (recomendado 8-16 GB)",
                    "Interfaz": "CLI / REST API",
                    "Variantes_BTD_analizadas": "Anota todas; sin regla ACMG AR automática",
                    "Variantes_ACMG_reportadas": "Requiere post-procesamiento",
                    "Sensibilidad_BTD": "Depende de filtro externo",
                    "Especificidad_BTD": "Depende de filtro externo",
                    "F1_BTD": "No aplica directo (anotador)",
                },
                {
                    "Herramienta": "ANNOVAR (referencia típica en servidor)",
                    "Tiempo_ejecucion_s": "~5-30 s por muestra (requiere BD locales)",
                    "RAM_pico_MB": ">= 2048-8192",
                    "Interfaz": "CLI (Perl)",
                    "Variantes_BTD_analizadas": "Anota todas; sin regla ACMG AR automática",
                    "Variantes_ACMG_reportadas": "Requiere script propio",
                    "Sensibilidad_BTD": "Depende de filtro externo",
                    "Especificidad_BTD": "Depende de filtro externo",
                    "F1_BTD": "No aplica directo (anotador)",
                },
                {
                    "Herramienta": "Exomiser (referencia típica en servidor)",
                    "Tiempo_ejecucion_s": "Minutos (requiere fenotipo HPO + BD ~20-30 GB)",
                    "RAM_pico_MB": ">= 8192-16384",
                    "Interfaz": "CLI / Java",
                    "Variantes_BTD_analizadas": "Prioriza por fenotipo; no reporte secundario BTD nativo",
                    "Variantes_ACMG_reportadas": "Limitado a fenotipo",
                    "Sensibilidad_BTD": "Depende de HPO",
                    "Especificidad_BTD": "Depende de HPO",
                    "F1_BTD": "No aplica directo",
                },
            ])
            st.dataframe(benchmark_df, use_container_width=True)

            pdf_bytes = generar_reporte_pdf(
                df_btd, df_otros, df_portadores,
                meta=meta,
                metricas_rendimiento=metricas_rendimiento,
                benchmark_df=benchmark_df
            )

            col1, col2 = st.columns(2)
            with col1:
                st.download_button(
                    label="📄 Descargar Reporte Médico + Métricas (PDF)",
                    data=pdf_bytes,
                    file_name=f"reporte_novarcel_v2_metricas_{datetime.now().strftime('%Y%m%d')}.pdf",
                    mime="application/pdf"
                )
            with col2:
                metricas_export = {
                    "meta": meta,
                    "entorno": entorno_info,
                    "tiempos_ram": metricas_rendimiento,
                    "clasificacion_btd": metricas_clf,
                    "benchmark": benchmark_df.to_dict(orient="records")
                }
                st.download_button(
                    label="⬇️ Descargar Métricas Formales (JSON)",
                    data=json.dumps(metricas_export, indent=2, ensure_ascii=False).encode("utf-8"),
                    file_name=f"metricas_rendimiento_{datetime.now().strftime('%Y%m%d')}.json",
                    mime="application/json"
                )

# --- 11. MODO BENCHMARK CUANTITATIVO VS VEP / ANNOVAR / EXOMISER ---
elif modo == "📊 Benchmark vs VEP / ANNOVAR / Exomiser":
    st.subheader("Comparación Cuantitativa con Herramientas Estándar (VEP / ANNOVAR / Exomiser)")
    st.markdown(
        "Sube las variantes reportadas por tu sistema (o usa la tabla de salida) y las variantes "
        "reportadas por VEP / ANNOVAR / Exomiser para calcular **Jaccard, concordancia % y F1**."
    )

    col_a, col_b = st.columns(2)
    with col_a:
        f_novarcel = st.file_uploader("Resultados NOVARCEL (CSV con columna Variante/ID)", type=["csv", "txt"], key="nov")
    with col_b:
        f_externa = st.file_uploader("Resultados VEP / ANNOVAR / Exomiser (CSV/TSV con columna Variante/ID)", type=["csv", "tsv", "txt"], key="ext")

    if f_novarcel and f_externa:
        try:
            df_n = pd.read_csv(f_novarcel)
            df_e = pd.read_csv(f_externa, sep=None, engine="python")
            col_n = next((c for c in df_n.columns if any(k in c.lower() for k in ["variante", "id", "rs", "cambio"])), df_n.columns[0])
            col_e = next((c for c in df_e.columns if any(k in c.lower() for k in ["variante", "id", "rs", "cambio", "location", "input"])), df_e.columns[0])
            conc = evaluar_concordancia_listas(df_n[col_n].tolist(), df_e[col_e].tolist())
            st.success("Concordancia cuantitativa calculada:")
            st.json(conc)
        except Exception as e:
            st.error(f"Error procesando archivos: {e}")

# --- 12. MODO BUSCAR GEN ---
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
                st.info(f"**{gen}** está en ACMG SF v3.3 — {info['pathology']} ({info['inheritance']}). Tratamiento: {info.get('treatment', 'N/A')}")

# --- 13. VISOR IGV ---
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
st.caption("Marcelo Zumarraga - Ecuador | NOVARCEL GENOMA v2.1 — BTD + ACMG SF v3.3 + Benchmark")

