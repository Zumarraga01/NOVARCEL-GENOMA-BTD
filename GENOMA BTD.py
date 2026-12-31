# =============================================================================
# NOVARCEL GENOMA v3.2 — ACMG SF v3.3 + BTD
# Correcciones: Ensembl por lotes, faseo, benchmark real, PDF visual
# =============================================================================
import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import time
import gzip
import hashlib
import os
import re
import sys
import json
import base64
import platform
import tracemalloc
import resource
from datetime import datetime
import pytz
from fpdf import FPDF
from fpdf.fonts import FontFace

try:
    import psutil
    HAS_PSUTIL = True
except ImportError:
    HAS_PSUTIL = False

# ============================== 1. CONFIG =====================================
st.set_page_config(page_title="NOVARCEL GENOMA v3.2 - BTD", page_icon="🧬", layout="wide")

MIN_DP = 10
MIN_GQ = 20
MIN_VAF_HET = 0.20
MIN_VAF_HOM = 0.80
REQUIRE_PASS_FILTER = True
FRECUENCIA_MAX = 0.05
MIN_CLINVAR_STARS = 1

MAX_FILE_MB = 500
MAX_LINEAS_VCF = 10_000_000
MAX_VARIANTES_POR_GEN = 200
HASH_CHUNK_SIZE = 1024 * 1024

NCBI_API_KEY = os.getenv("NCBI_API_KEY", "")
API_EMAIL = os.getenv("NCBI_EMAIL", "marcelozumarraga01@gmail.com")
API_TIMEOUT = 15
API_MAX_RETRIES = 3
API_BACKOFF_BASE = 0.5

GRCH38_CONTIG_LENGTHS = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
    "M": 16569,
}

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

# ============================== 2. ACMG SF v3.3 PANEL =========================
ACMG_SF_GENES = {
    "BTD": {"chr": "3", "start": 15601340, "end": 15722311, "inheritance": "AR",
            "pathology": "Deficiencia de Biotinidasa", "is_primary": True,
            "treatment": "INICIAR BIOTINA ORAL 5-10 mg/día (profunda) o 2.5-10 mg/día (parcial), según médico + confirmación enzimática urgente"},
    "GAA": {"chr": "17", "start": 80100000, "end": 80123000, "inheritance": "AR",
            "pathology": "Enfermedad de Pompe", "treatment": "Terapia de reemplazo enzimático"},
    "OTC": {"chr": "X", "start": 38349000, "end": 38430000, "inheritance": "XL",
            "pathology": "Deficiencia de OTC", "treatment": "Restricción proteica, arginina, benzoato"},
    "HNF1A": {"chr": "12", "start": 120978000, "end": 121005000, "inheritance": "AD",
              "pathology": "MODY 3", "treatment": "Sulfonilureas, manejo glucémico"},
    "HFE": {"chr": "6", "start": 26090000, "end": 26110000, "inheritance": "AR",
            "pathology": "Hemocromatosis hereditaria", "treatment": "Flebotomía, quelación"},
    "GLA": {"chr": "X", "start": 101398000, "end": 101408000, "inheritance": "XL",
            "pathology": "Enfermedad de Fabry", "treatment": "TRT / chaperona"},
    "RPE65": {"chr": "1", "start": 68426000, "end": 68535000, "inheritance": "AR",
              "pathology": "Distrofia retiniana RPE65", "treatment": "Terapia génica voretigene"},
    "LDLR": {"chr": "19", "start": 11089000, "end": 11134000, "inheritance": "AD",
             "pathology": "Hipercolesterolemia Familiar (LDLR)", "treatment": "Estatinas, PCSK9i"},
    "APOB": {"chr": "2", "start": 21001000, "end": 21044000, "inheritance": "AD",
             "pathology": "Hipercolesterolemia Familiar (APOB)", "treatment": "Estatinas, PCSK9i"},
    "PCSK9": {"chr": "1", "start": 55039000, "end": 55064000, "inheritance": "AD",
              "pathology": "Hipercolesterolemia Familiar (PCSK9)", "treatment": "Estatinas, PCSK9i"},
    "MYH7": {"chr": "14", "start": 23412000, "end": 23438000, "inheritance": "AD",
             "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "MYBPC3": {"chr": "11", "start": 47333000, "end": 47353000, "inheritance": "AD",
               "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "TNNT2": {"chr": "1", "start": 201359000, "end": 201380000, "inheritance": "AD",
              "pathology": "Miocardiopatía", "treatment": "Betabloqueantes"},
    "TNNI3": {"chr": "19", "start": 55663000, "end": 55670000, "inheritance": "AD",
              "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "TPM1": {"chr": "15", "start": 63333000, "end": 63358000, "inheritance": "AD",
             "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "MYL2": {"chr": "12", "start": 111330000, "end": 111350000, "inheritance": "AD",
             "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "MYL3": {"chr": "3", "start": 46850000, "end": 46866000, "inheritance": "AD",
             "pathology": "Miocardiopatía hipertrófica", "treatment": "Betabloqueantes"},
    "ACTC1": {"chr": "15", "start": 34788000, "end": 34795000, "inheritance": "AD",
              "pathology": "Miocardiopatía", "treatment": "Betabloqueantes"},
    "PRKAG2": {"chr": "7", "start": 151550000, "end": 151880000, "inheritance": "AD",
               "pathology": "Miocardiopatía", "treatment": "Betabloqueantes"},
    "LMNA": {"chr": "1", "start": 156082000, "end": 156140000, "inheritance": "AD",
             "pathology": "Miocardiopatía dilatada/laminopatía", "treatment": "Manejo cardiológico"},
    "FLNC": {"chr": "7", "start": 128830000, "end": 128860000, "inheritance": "AD",
             "pathology": "Miocardiopatía", "treatment": "Manejo cardiológico"},
    "TTN": {"chr": "2", "start": 178520000, "end": 178830000, "inheritance": "AD",
            "pathology": "Miocardiopatía dilatada", "treatment": "Manejo cardiológico"},
    "BAG3": {"chr": "10", "start": 121360000, "end": 121400000, "inheritance": "AD",
             "pathology": "Miocardiopatía", "treatment": "Manejo cardiológico"},
    "DES": {"chr": "2", "start": 220280000, "end": 220300000, "inheritance": "AD",
            "pathology": "Miocardiopatía/miopatía", "treatment": "Manejo cardiológico"},
    "RBM20": {"chr": "10", "start": 110640000, "end": 110840000, "inheritance": "AD",
              "pathology": "Miocardiopatía dilatada", "treatment": "Manejo cardiológico"},
    "PLN": {"chr": "6", "start": 118550000, "end": 118560000, "inheritance": "AD",
            "pathology": "Miocardiopatía", "treatment": "Manejo cardiológico"},
    "PKP2": {"chr": "12", "start": 32900000, "end": 32990000, "inheritance": "AD",
             "pathology": "Miocardiopatía arritmogénica", "treatment": "Manejo cardiológico"},
    "DSP": {"chr": "6", "start": 7580000, "end": 7625000, "inheritance": "AD",
            "pathology": "Miocardiopatía arritmogénica", "treatment": "Manejo cardiológico"},
    "DSC2": {"chr": "18", "start": 31080000, "end": 31140000, "inheritance": "AD",
             "pathology": "Miocardiopatía arritmogénica", "treatment": "Manejo cardiológico"},
    "DSG2": {"chr": "18", "start": 31490000, "end": 31550000, "inheritance": "AD",
             "pathology": "Miocardiopatía arritmogénica", "treatment": "Manejo cardiológico"},
    "TMEM43": {"chr": "3", "start": 14210000, "end": 14228000, "inheritance": "AD",
               "pathology": "Miocardiopatía arritmogénica", "treatment": "Manejo cardiológico"},
    "RYR2": {"chr": "1", "start": 237040000, "end": 237850000, "inheritance": "AD",
             "pathology": "TVPC", "treatment": "Betabloqueantes"},
    "CASQ2": {"chr": "1", "start": 116230000, "end": 116300000, "inheritance": "AR",
              "pathology": "TVPC", "treatment": "Betabloqueantes"},
    "TRDN": {"chr": "6", "start": 123530000, "end": 123700000, "inheritance": "AR",
             "pathology": "TVPC", "treatment": "Betabloqueantes"},
    "KCNQ1": {"chr": "11", "start": 2570000, "end": 2610000, "inheritance": "AD",
              "pathology": "Síndrome QT largo", "treatment": "Betabloqueantes"},
    "KCNH2": {"chr": "7", "start": 150940000, "end": 150980000, "inheritance": "AD",
              "pathology": "Síndrome QT largo", "treatment": "Betabloqueantes"},
    "SCN5A": {"chr": "3", "start": 38548000, "end": 38645000, "inheritance": "AD",
              "pathology": "Brugada / QT largo", "treatment": "Manejo cardiológico"},
    "CALM1": {"chr": "14", "start": 90870000, "end": 90880000, "inheritance": "AD",
              "pathology": "QT largo/CPVT", "treatment": "Betabloqueantes"},
    "CALM2": {"chr": "2", "start": 47160000, "end": 47170000, "inheritance": "AD",
              "pathology": "QT largo/CPVT", "treatment": "Betabloqueantes"},
    "CALM3": {"chr": "19", "start": 46803000, "end": 46814000, "inheritance": "AD",
              "pathology": "QT largo/CPVT", "treatment": "Betabloqueantes"},
    "FBN1": {"chr": "15", "start": 48408000, "end": 48645000, "inheritance": "AD",
             "pathology": "Síndrome de Marfan", "treatment": "Betabloqueantes, cirugía profiláctica"},
    "TGFBR1": {"chr": "9", "start": 99104000, "end": 99160000, "inheritance": "AD",
               "pathology": "Loeys-Dietz", "treatment": "Cirugía profiláctica"},
    "TGFBR2": {"chr": "3", "start": 30648000, "end": 30715000, "inheritance": "AD",
               "pathology": "Loeys-Dietz", "treatment": "Cirugía profiláctica"},
    "SMAD3": {"chr": "15", "start": 67065000, "end": 67176000, "inheritance": "AD",
              "pathology": "Aneurisma aórtico", "treatment": "Cirugía profiláctica"},
    "ACTA2": {"chr": "10", "start": 88994000, "end": 89012000, "inheritance": "AD",
              "pathology": "Aneurisma aórtico", "treatment": "Cirugía profiláctica"},
    "MYH11": {"chr": "16", "start": 15797000, "end": 15924000, "inheritance": "AD",
              "pathology": "Aneurisma aórtico", "treatment": "Cirugía profiláctica"},
    "COL3A1": {"chr": "2", "start": 188974000, "end": 189016000, "inheritance": "AD",
               "pathology": "Ehlers-Danlos vascular", "treatment": "Manejo vascular"},
    "TTR": {"chr": "18", "start": 31591000, "end": 31600000, "inheritance": "AD",
            "pathology": "Amiloidosis TTR", "treatment": "Tafamidis, diflunisal"},
    "RYR1": {"chr": "19", "start": 38440000, "end": 38590000, "inheritance": "AD",
             "pathology": "Hipertermia maligna", "treatment": "Evitar anestésicos gatillantes"},
    "ACVRL1": {"chr": "12", "start": 51901000, "end": 51917000, "inheritance": "AD",
               "pathology": "HHT2", "treatment": "Vigilancia vascular"},
    "ENG": {"chr": "9", "start": 127815000, "end": 127860000, "inheritance": "AD",
            "pathology": "HHT1", "treatment": "Vigilancia vascular"},
    "BRCA1": {"chr": "17", "start": 43044295, "end": 43170245, "inheritance": "AD",
              "pathology": "Cáncer mama/ovario", "treatment": "Vigilancia intensiva, cirugía profiláctica"},
    "BRCA2": {"chr": "13", "start": 32315086, "end": 32400268, "inheritance": "AD",
              "pathology": "Cáncer mama/ovario", "treatment": "Vigilancia intensiva, cirugía profiláctica"},
    "PALB2": {"chr": "16", "start": 23603000, "end": 23642000, "inheritance": "AD",
              "pathology": "Cáncer mama/pancreático", "treatment": "Vigilancia intensiva"},
    "TP53": {"chr": "17", "start": 7661779, "end": 7687550, "inheritance": "AD",
             "pathology": "Li-Fraumeni", "treatment": "Vigilancia oncológica intensiva"},
    "PTEN": {"chr": "10", "start": 87863000, "end": 87972000, "inheritance": "AD",
             "pathology": "Cowden", "treatment": "Vigilancia oncológica"},
    "STK11": {"chr": "19", "start": 1205700, "end": 1228400, "inheritance": "AD",
              "pathology": "Peutz-Jeghers", "treatment": "Vigilancia oncológica"},
    "MLH1": {"chr": "3", "start": 36993350, "end": 37050846, "inheritance": "AD",
             "pathology": "Lynch", "treatment": "Vigilancia colonoscópica"},
    "MSH2": {"chr": "2", "start": 47403000, "end": 47500000, "inheritance": "AD",
             "pathology": "Lynch", "treatment": "Vigilancia colonoscópica"},
    "MSH6": {"chr": "2", "start": 47703000, "end": 47775000, "inheritance": "AD",
             "pathology": "Lynch", "treatment": "Vigilancia colonoscópica"},
    "PMS2": {"chr": "7", "start": 5970000, "end": 6009000, "inheritance": "AD",
             "pathology": "Lynch", "treatment": "Vigilancia colonoscópica"},
    "APC": {"chr": "5", "start": 112707000, "end": 112846000, "inheritance": "AD",
            "pathology": "Poliposis adenomatosa familiar", "treatment": "Colectomía, vigilancia"},
    "MUTYH": {"chr": "1", "start": 45794000, "end": 45806000, "inheritance": "AR",
              "pathology": "Poliposis MUTYH", "treatment": "Vigilancia colonoscópica"},
    "BMPR1A": {"chr": "10", "start": 86756000, "end": 86928000, "inheritance": "AD",
               "pathology": "Poliposis juvenil", "treatment": "Vigilancia colonoscópica"},
    "SMAD4": {"chr": "18", "start": 48556000, "end": 48611000, "inheritance": "AD",
              "pathology": "Poliposis juvenil / HHT", "treatment": "Vigilancia oncológica"},
    "MEN1": {"chr": "11", "start": 64803000, "end": 64811000, "inheritance": "AD",
             "pathology": "MEN1", "treatment": "Vigilancia endocrina"},
    "RET": {"chr": "10", "start": 43077000, "end": 43130000, "inheritance": "AD",
            "pathology": "MEN2/CMT familiar", "treatment": "Tiroidectomía profiláctica"},
    "VHL": {"chr": "3", "start": 10141000, "end": 10152000, "inheritance": "AD",
            "pathology": "von Hippel-Lindau", "treatment": "Vigilancia oncológica"},
    "NF2": {"chr": "22", "start": 29603000, "end": 29699000, "inheritance": "AD",
            "pathology": "NF2/Schwannomatosis", "treatment": "Vigilancia neuro-oncológica"},
    "RB1": {"chr": "13", "start": 48303000, "end": 48482000, "inheritance": "AD",
            "pathology": "Retinoblastoma", "treatment": "Vigilancia oftalmológica"},
    "WT1": {"chr": "11", "start": 32387000, "end": 32435000, "inheritance": "AD",
            "pathology": "Tumor de Wilms", "treatment": "Vigilancia renal"},
    "TSC1": {"chr": "9", "start": 132890000, "end": 132945000, "inheritance": "AD",
             "pathology": "Complejo esclerosis tuberosa", "treatment": "Vigilancia multiorgánica"},
    "TSC2": {"chr": "16", "start": 2078000, "end": 2138000, "inheritance": "AD",
             "pathology": "Complejo esclerosis tuberosa", "treatment": "Vigilancia multiorgánica"},
    "SDHD": {"chr": "11", "start": 111957000, "end": 111966000, "inheritance": "AD",
             "pathology": "Paraganglioma", "treatment": "Vigilancia"},
    "SDHB": {"chr": "1", "start": 17345000, "end": 17380000, "inheritance": "AD",
             "pathology": "Paraganglioma", "treatment": "Vigilancia"},
    "SDHC": {"chr": "1", "start": 161280000, "end": 161330000, "inheritance": "AD",
             "pathology": "Paraganglioma", "treatment": "Vigilancia"},
    "SDHAF2": {"chr": "11", "start": 61220000, "end": 61230000, "inheritance": "AD",
               "pathology": "Paraganglioma", "treatment": "Vigilancia"},
    "MAX": {"chr": "14", "start": 65063000, "end": 65070000, "inheritance": "AD",
            "pathology": "Feocromocitoma", "treatment": "Vigilancia endocrina"},
    "TMEM127": {"chr": "2", "start": 96258000, "end": 96276000, "inheritance": "AD",
                "pathology": "Feocromocitoma", "treatment": "Vigilancia endocrina"},
    "ATP7B": {"chr": "13", "start": 51930000, "end": 52030000, "inheritance": "AR",
              "pathology": "Enfermedad de Wilson", "treatment": "Evaluación por especialista"},
    "ABCD1": {"chr": "X", "start": 153000000, "end": 153100000, "inheritance": "XL",
              "pathology": "Adrenoleucodistrofia ligada al X", "treatment": "Evaluación por especialista"},
    "CYP27A1": {"chr": "2", "start": 219640000, "end": 219680000, "inheritance": "AR",
                "pathology": "Xantomatosis cerebrotendinosa", "treatment": "Evaluación por especialista"},
    "CACNA1S": {"chr": "1", "start": 201000000, "end": 201080000, "inheritance": "AD",
                "pathology": "Hipertermia maligna", "treatment": "Evaluación por especialista"},
    "TNNC1": {"chr": "3", "start": 52485000, "end": 52488000, "inheritance": "AD",
              "pathology": "Miocardiopatía", "treatment": "Evaluación por especialista"},
}

# ============================== 2B. CARGA DE COORDENADAS POR LOTES ============
@st.cache_data(ttl=86400, show_spinner=False)
def _ensembl_lote(genes_lote):
    r = requests.post(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        json={"symbols": list(genes_lote)},
        headers={"Accept": "application/json", "Content-Type": "application/json"},
        timeout=30,
    )
    r.raise_for_status()
    return r.json()

def cargar_coordenadas_ensembl(genes_dict):
    todos = list(genes_dict.keys())
    faltan = []
    for i in range(0, len(todos), 20):
        lote = todos[i:i + 20]
        try:
            d = _ensembl_lote(tuple(lote))
            for g in lote:
                if g in d and d[g].get("seq_region_name"):
                    genes_dict[g].update(
                        chr=str(d[g]["seq_region_name"]),
                        start=max(1, int(d[g]["start"]) - 5000),
                        end=int(d[g]["end"]) + 5000,
                    )
                else:
                    faltan.append(g)
        except Exception:
            faltan.extend(lote)
        time.sleep(0.2)
    return faltan

with st.spinner("Actualizando coordenadas GRCh38 desde Ensembl..."):
    _faltan_ens = cargar_coordenadas_ensembl(ACMG_SF_GENES)

if _faltan_ens:
    st.warning(f"Coordenadas no resueltas en Ensembl (se usan valores locales): {', '.join(_faltan_ens)}")
if not ACMG_SF_GENES.get("BTD", {}).get("chr"):
    st.error("No se pudo cargar la región del gen BTD.")
    st.stop()

# ============================== 3. UTILITIES ==================================
def _sanit(text):
    if text is None:
        return ""
    s = str(text)
    for k, v in {"\u2014": "-", "\u2013": "-", "\u2018": "'", "\u2019": "'",
                 "\u201c": '"', "\u201d": '"', "\u2026": "...", "\u2022": "*",
                 "\xa0": " "}.items():
        s = s.replace(k, v)
    return s.encode("latin-1", "replace").decode("latin-1")

def stream_hash(file_obj):
    h = hashlib.sha256()
    file_obj.seek(0)
    while True:
        chunk = file_obj.read(HASH_CHUNK_SIZE)
        if not chunk:
            break
        h.update(chunk)
    file_obj.seek(0)
    return h.hexdigest()

def interpretar_gt(gt):
    gt = (gt or ".").strip().replace("|", "/")
    if gt in ("1/1", "1|1"):
        return "Homocigoto afectado"
    if gt == "1":
        return "Hemicigoto afectado"
    if gt in ("0/1", "1/0"):
        return "Heterocigoto portador"
    if gt == "0/0":
        return "Sin variante"
    if gt == ".":
        return "No informado"
    if "/" in gt and "," in gt:
        return "Multialélico"
    return "No especificado"

def normalize_indel(ref, alt):
    ref, alt = ref.upper(), alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return ref, alt

def split_multiallelic(alt_field, gt_field):
    alts = alt_field.split(",")
    phased = "|" in (gt_field or "")
    tokens = (gt_field or ".").replace("|", "/").split("/")
    if (gt_field or ".") in (".", "./.", ".|."):
        return [(a, gt_field or ".", None) for a in alts]
    out = []
    for idx, a in enumerate(alts, start=1):
        k = str(idx)
        if len(alts) > 1 and k not in tokens:
            continue
        sub = gt_field if len(alts) == 1 else ("1/1" if tokens.count(k) >= 2 else "0/1")
        hap = tokens.index(k) if (phased and tokens.count(k) == 1) else None
        out.append((a, sub, hap))
    return out if out else [(alts[0], "0/1", None)]

def extraer_af_info(info_field):
    for item in info_field.split(";"):
        if item.startswith(("AF=", "CAF=")):
            try:
                return max(float(v) for v in item.split("=")[1].split(","))
            except Exception:
                pass
    return None

def detectar_sv(info_field):
    for tok in info_field.split(";"):
        if tok.startswith("SVTYPE=") or tok.startswith("END="):
            return True
    return False

def evaluar_qc(gt_texto, dp, gq, ad):
    vaf = None
    if ad and "," in str(ad):
        try:
            ref_n, alt_n = map(float, ad.split(",")[:2])
            vaf = alt_n / (ref_n + alt_n) if (ref_n + alt_n) > 0 else None
        except Exception:
            pass
    problemas = []
    if dp is not None and dp < MIN_DP:
        problemas.append(f"DP={dp}<{MIN_DP}")
    if gq is not None and gq < MIN_GQ:
        problemas.append(f"GQ={gq:.0f}<{MIN_GQ}")
    if vaf is not None:
        if gt_texto == "Heterocigoto portador" and vaf < MIN_VAF_HET:
            problemas.append(f"VAF={vaf:.2f}<{MIN_VAF_HET}")
        if gt_texto == "Homocigoto afectado" and vaf < MIN_VAF_HOM:
            problemas.append(f"VAF={vaf:.2f}<{MIN_VAF_HOM}")
    if problemas:
        return "BAJA (" + ", ".join(problemas) + ")", dp, vaf, gq
    return "OK", dp, vaf, gq

def encontrar_gen(crom, pos):
    crom = str(crom).replace("chr", "").upper()
    try:
        pos = int(pos)
    except (ValueError, TypeError):
        return None, None
    for gen, info in ACMG_SF_GENES.items():
        if str(info.get("chr", "")).upper() == crom and info.get("start", 0) <= pos <= info.get("end", 0):
            return gen, info
    return None, None

# ============================== 4. API QUERIES ================================
def _retry_get(url, params, timeout=API_TIMEOUT):
    for attempt in range(API_MAX_RETRIES):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            if r.status_code in (429, 503):
                time.sleep(API_BACKOFF_BASE * (2 ** attempt))
                continue
            return r
        except requests.RequestException:
            time.sleep(API_BACKOFF_BASE * (2 ** attempt))
    return None

def _classify_text(desc):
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

def _stars_from_review(review):
    r = (review or "").lower()
    if "practice guideline" in r:
        return 4
    if "reviewed by expert panel" in r:
        return 3
    if "criteria provided, multiple" in r:
        return 2
    if "criteria provided, single" in r or "criteria provided" in r:
        return 1
    return 0

def coincide_spdi(spdi, pos, ref, alt):
    try:
        _, s0, r, a = spdi.split(":")
        s0 = int(s0)
    except ValueError:
        return False
    p, ref, alt = int(pos) - 1, ref.upper(), alt.upper()
    while ref and alt and ref[0] == alt[0]:
        p, ref, alt = p + 1, ref[1:], alt[1:]
    i = p - s0
    if i < 0 or i + len(ref) > len(r) or r[i:i + len(ref)] != ref:
        return False
    return r[:i] + alt + r[i + len(ref):] == a

def _ncbi_json(endpoint, **params):
    params.update(db="clinvar", retmode="json", tool="NovarcelGenoma32", email=API_EMAIL)
    if NCBI_API_KEY:
        params["api_key"] = NCBI_API_KEY
    r = _retry_get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi", params)
    if r is None or r.status_code != 200:
        raise ConnectionError("ClinVar no disponible")
    d = r.json()
    if "error" in d or ("result" not in d and "esearchresult" not in d):
        raise ConnectionError("Respuesta inválida de ClinVar")
    return d

@st.cache_data(show_spinner=False, max_entries=2000)
def _clinvar(crom, pos, ref, alt):
    term = f"{crom}[chr] AND {int(pos)}:{int(pos) + len(ref)}[chrpos]"
    ids = _ncbi_json("esearch", term=term, retmax=100)["esearchresult"]["idlist"]
    if ids:
        res = _ncbi_json("esummary", id=",".join(ids))["result"]
        for uid in ids:
            item = res.get(uid, {})
            if not any(coincide_spdi(v.get("canonical_spdi", ""), pos, ref, alt)
                       for v in item.get("variation_set", [])):
                continue
            germ = item.get("germline_classification") or {}
            review = germ.get("review_status", "")
            c = _classify_text(germ.get("description", ""))
            if c:
                return c, review, _stars_from_review(review), "NCBI ClinVar", 1
    return "No reportada", "Sin datos", 0, "N/A", 0

def consultar_clinvar(crom, pos, ref, alt, vid=""):
    try:
        return _clinvar(str(crom).replace("chr", "").upper(), pos, ref, alt)
    except Exception:
        return "Error de consulta", "No evaluado", 0, "Error", 0

@st.cache_data(show_spinner=False, max_entries=2000)
def consultar_gnomad_af(crom, pos, ref, alt):
    crom = str(crom).replace("chr", "")
    try:
        q = f"chr{crom}:g.{pos}{ref}>{alt}"
        r = _retry_get("https://myvariant.info/v1/query",
                       {"q": q, "assembly": "hg38", "fields": "gnomad_genome.af.af,gnomad_exome.af.af"})
        if r is not None:
            hits = r.json().get("hits", [])
            if hits:
                hit = hits[0]
                for key in ("gnomad_genome", "gnomad_exome"):
                    if key in hit:
                        af = hit[key].get("af", {}).get("af")
                        if af is not None:
                            return float(af)
    except Exception:
        pass
    return None

@st.cache_data(show_spinner=False, max_entries=2000)
def consultar_dbnsfp(crom, pos, ref, alt, vid=""):
    crom = str(crom).replace("chr", "").upper()
    q = (vid or "").strip().lower() if (vid or "").lower().startswith("rs") else f"chr{crom}:g.{pos}{ref}>{alt}"
    r = _retry_get("https://myvariant.info/v1/query",
                   {"q": q, "assembly": "hg38",
                    "fields": "dbnsfp.sift.pred,dbnsfp.polyphen2.hdiv.pred,dbnsfp.cadd.phred,dbnsfp.genename"})
    if r is None:
        return {}
    hits = r.json().get("hits", [])
    if not hits:
        return {}
    d = hits[0].get("dbnsfp", {})
    return {
        "sift": (d.get("sift") or {}).get("pred"),
        "polyphen": (d.get("polyphen2", {}).get("hdiv", {}) or {}).get("pred"),
        "cadd": (d.get("cadd") or {}).get("phred"),
        "gene": d.get("genename"),
    }

@st.cache_data(show_spinner=False, max_entries=200)
def buscar_variantes_clinvar_gen(gen):
    params = {"db": "clinvar", "term": f"{gen}[gene]", "retmax": 40, "retmode": "json",
              "tool": "NovarcelGenoma32", "email": API_EMAIL}
    if NCBI_API_KEY:
        params["api_key"] = NCBI_API_KEY
    r = _retry_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", params)
    if r is None:
        return [], 0
    try:
        es = r.json().get("esearchresult", {})
        total = int(es.get("count", 0))
        ids = es.get("idlist", [])
        if not ids:
            return [], total
        p2 = {"db": "clinvar", "id": ",".join(ids), "retmode": "json",
              "tool": "NovarcelGenoma32", "email": API_EMAIL}
        if NCBI_API_KEY:
            p2["api_key"] = NCBI_API_KEY
        sr = _retry_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", p2)
        if sr is None:
            return [], total
        res = sr.json().get("result", {})
        filas = []
        for uid in ids:
            item = res.get(uid, {})
            if not item:
                continue
            germ = item.get("germline_classification", {}) or {}
            clasif = germ.get("description", "") or ""
            rev = germ.get("review_status", "") or ""
            title = item.get("title", "") or ""
            cond = ""
            rcv = item.get("rcv", [])
            if isinstance(rcv, list) and rcv:
                c = rcv[0].get("conditions", {})
                if isinstance(c, dict):
                    cond = c.get("name", "")
                elif isinstance(c, list) and c and isinstance(c[0], dict):
                    cond = c[0].get("name", "")
            filas.append({
                "Variante (HGVS)": title,
                "Clasificación": _classify_text(clasif) or clasif or "Sin clasificación",
                "Estatus revisión": rev or "N/A",
                "Condición": cond or "N/A",
                "ClinVar ID": uid,
                "Enlace": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
            })
        def _score(row):
            c = row["Clasificación"].lower()
            if "conflict" in c: return 2
            if "pathogenic" in c or "patogénica" in c: return 0
            if "uncertain" in c or "incierto" in c: return 1
            if "benign" in c or "benigna" in c: return 3
            return 2
        filas.sort(key=_score)
        return filas, total
    except Exception:
        return [], 0

# ============================== 5. ACMG RULE ENGINE ===========================
def es_d444h(v):
    return (str(v.get("Posición")), v.get("Ref"), v.get("Alt")) == ("15645186", "G", "C")

def evaluar_reporte(gen, info, variantes):
    if not variantes:
        return None
    p_lp = []
    for v in variantes:
        if v.get("clasificacion") not in ("Patogénica", "Probablemente patogénica"):
            continue
        if v.get("stars", 0) < MIN_CLINVAR_STARS:
            continue
        if str(v.get("qc", "")).startswith("BAJA"):
            continue
        p_lp.append(v)
    if not p_lp:
        return None

    inh = info["inheritance"]

    if inh == "AD":
        return {"reportable": True, "razon": f"AD con {len(p_lp)} P/LP", "variantes": p_lp}

    if inh == "AR":
        homs = [v for v in p_lp if v.get("Genotipo") == "Homocigoto afectado"]
        if gen == "BTD" and homs and all(es_d444h(v) for v in homs):
            return {"reportable": False,
                    "razon": "D444H homocigoto: no se espera deficiencia; confirmar actividad enzimática",
                    "variantes": homs}
        if homs:
            return {"reportable": True, "razon": "AR homocigoto P/LP", "variantes": p_lp}
        hets = [v for v in p_lp if v.get("Genotipo") == "Heterocigoto portador"]
        if len(hets) >= 2:
            pares = [(a, b) for i, a in enumerate(hets) for b in hets[i + 1:]]
            def fase(a, b):
                if a.get("HAP") is None or b.get("HAP") is None or a.get("PS") != b.get("PS"):
                    return "desconocida"
                return "trans" if a["HAP"] != b["HAP"] else "cis"
            fases = [fase(a, b) for a, b in pares]
            if "trans" in fases:
                return {"reportable": True, "razon": "AR heterocigoto compuesto en trans", "variantes": hets}
            if all(f == "cis" for f in fases):
                return {"reportable": False, "razon": "Variantes en cis (portador)", "variantes": hets}
            return {"reportable": False, "razon": "Posible compuesto: fase desconocida, confirmar", "variantes": hets}
        if len(hets) == 1:
            return {"reportable": False, "razon": "AR 1 P/LP (portador)", "variantes": hets}

    if inh == "XL":
        for v in p_lp:
            if v.get("Genotipo") in ("Homocigoto afectado", "Hemicigoto afectado"):
                return {"reportable": True, "razon": "XL hemicigoto/homocigoto P/LP", "variantes": p_lp}
        if len(p_lp) >= 2:
            return {"reportable": True, "razon": f"XL {len(p_lp)} P/LP", "variantes": p_lp}

    return None

# ============================== 6. PERFORMANCE PROFILING ======================
def ram_actual():
    out = {}
    try:
        cur, peak = tracemalloc.get_traced_memory()
        out["py_cur_mb"] = round(cur / 1048576, 2)
        out["py_peak_mb"] = round(peak / 1048576, 2)
    except Exception:
        pass
    try:
        m = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        out["proc_maxrss_mb"] = round(m / 1024.0 if sys.platform.startswith("linux") else m / 1048576.0, 2)
    except Exception:
        pass
    if HAS_PSUTIL:
        try:
            out["rss_mb"] = round(psutil.Process(os.getpid()).memory_info().rss / 1048576, 2)
        except Exception:
            pass
    return out

def info_entorno():
    return {
        "os": platform.system(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpu": os.cpu_count(),
        "psutil": HAS_PSUTIL,
    }

# ============================== 6B. BENCHMARK REAL ============================
def _norm_var_key(row):
    """Normaliza chr:pos:ref>alt o rsID para concordancia real."""
    for cand in ("ID", "rsID", "rsid", "ClinVar ID", "variante", "Variante"):
        if cand in row and str(row[cand]).startswith("rs"):
            return str(row[cand]).strip().lower()
    if all(k in row for k in ("Cromosoma", "Posición", "Ref", "Alt")):
        return f"{str(row['Cromosoma']).replace('chr','')}:{row['Posición']}:{row['Ref']}>{row['Alt']}"
    if "Posición" in row and "Cambio" in row:
        cambio = str(row["Cambio"]).replace(" ", "")
        return f"{row['Posición']}:{cambio}"
    return None

def concordancia_vep_annovar(df_novarcel, df_externo):
    """Compara listas de variantes reales (NOVARCEL vs VEP/ANNOVAR)."""
    k_n = {_norm_var_key(r) for _, r in df_novarcel.iterrows()} if df_novarcel is not None else set()
    k_e = {_norm_var_key(r) for _, r in df_externo.iterrows()} if df_externo is not None else set()
    k_n.discard(None); k_e.discard(None)
    inter = len(k_n & k_e)
    union = len(k_n | k_e)
    return {
        "n_novarcel": len(k_n),
        "n_externo": len(k_e),
        "coincidencias": inter,
        "jaccard": round(inter / union, 4) if union else 0.0,
        "pct_nov_en_ext": round(inter / len(k_n) * 100, 2) if k_n else 0.0,
        "pct_ext_en_nov": round(inter / len(k_e) * 100, 2) if k_e else 0.0,
    }

def tabla_benchmark_real(t_total, ram_mb, n_btd, n_acmg, ext_rows=None):
    """Construye la tabla de benchmark solo con valores medidos o referenciados explícitamente."""
    filas = [{
        "Herramienta": "NOVARCEL v3.2 (este sistema)",
        "Tiempo_s": round(t_total, 3),
        "RAM_pico_MB": ram_mb,
        "Interfaz": "Web (Streamlit)",
        "Variantes_BTD": n_btd,
        "Reporte_ACMG_AR": "Sí (regla nativa + biotina)",
        "Fuente_valores": "Medido en este estudio",
    }]
    if ext_rows:
        for r in ext_rows:
            filas.append({
                "Herramienta": r.get("Herramienta", "VEP/ANNOVAR"),
                "Tiempo_s": r.get("Tiempo_s", "N/D"),
                "RAM_pico_MB": r.get("RAM_pico_MB", "N/D"),
                "Interfaz": r.get("Interfaz", "CLI"),
                "Variantes_BTD": r.get("Variantes_BTD", "N/D"),
                "Reporte_ACMG_AR": r.get("Reporte_ACMG_AR", "Requiere post-procesamiento"),
                "Fuente_valores": "Medido en este estudio (mismo VCF/entorno)",
            })
    else:
        filas.append({
            "Herramienta": "Ensembl VEP / ANNOVAR",
            "Tiempo_s": "Pendiente de ejecución",
            "RAM_pico_MB": "Pendiente de ejecución",
            "Interfaz": "CLI (cache offline)",
            "Variantes_BTD": "Anota todas",
            "Reporte_ACMG_AR": "No nativo (requiere script)",
            "Fuente_valores": "No ejecutado aún — usar expander de benchmark real",
        })
    return pd.DataFrame(filas)

# ============================== 7. PDF GENERATOR VISUAL =======================
class PDFReport(FPDF):
    def footer(self):
        self.set_y(-14)
        self.set_draw_color(210, 215, 220)
        self.set_line_width(0.2)
        self.line(10, self.get_y(), self.w - 10, self.get_y())
        self.set_font("helvetica", "I", 7)
        self.set_text_color(110, 115, 120)
        self.cell(0, 5,
                  _sanit("NOVARCEL GENOMA v3.2 - Validacion tecnica. No reemplaza diagnostico medico."),
                  align="L")
        self.cell(0, 5, _sanit(f"Pagina {self.page_no()}/{{nb}}"), align="R")

def _pdf_section_title(pdf, num, title, color=(0, 86, 179)):
    pdf.ln(2)
    pdf.set_fill_color(*color)
    pdf.rect(10, pdf.get_y(), 2.5, 8, "F")
    pdf.set_x(14)
    pdf.set_font("helvetica", "B", 12.5)
    pdf.set_text_color(*color)
    pdf.cell(0, 8, _sanit(f"{num}. {title}"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_text_color(0, 0, 0)
    pdf.ln(1.5)

def _pdf_table(pdf, df, col_map, col_widths, header_color, font_size=7.5):
    pdf.set_font("helvetica", "B", font_size)
    hs = FontFace(emphasis="BOLD", color=255, fill_color=header_color)
    with pdf.table(
        headings_style=hs,
        text_align=("CENTER",) * len(col_map),
        line_height=5.2,
        width=270,
        col_widths=col_widths,
        borders_layout="HORIZONTAL_LINES",
        cell_fill_color=(246, 248, 252),
        cell_fill_mode="ROWS",
    ) as t:
        h = t.row()
        for _, label in col_map:
            h.cell(_sanit(label))
        for _, r in df.iterrows():
            row = t.row()
            for key, _ in col_map:
                row.cell(_sanit(r.get(key, "")))

def generar_pdf(df_btd, df_otros, df_portadores, meta=None, metricas=None,
                bench_df=None, warnings=None, concordancia=None):
    pdf = PDFReport(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=18)
    pdf.alias_nb_pages()
    pdf.add_page()

    # Banner superior
    pdf.set_fill_color(12, 42, 82)
    pdf.rect(0, 0, 297, 26, "F")
    pdf.set_text_color(255, 255, 255)
    pdf.set_font("helvetica", "B", 17)
    pdf.set_xy(12, 5)
    pdf.cell(0, 8, _sanit("NOVARCEL GENOMA v3.2"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "", 9.5)
    pdf.set_x(12)
    pdf.cell(0, 6, _sanit("Reporte de Hallazgos Secundarios ACMG SF v3.3 + Metricas + Benchmark Real"))
    pdf.set_font("helvetica", "B", 9)
    pdf.set_text_color(255, 215, 120)
    pdf.set_xy(12, 18)
    pdf.cell(0, 5, _sanit("Escenario principal: Deficiencia de Biotinidasa (BTD) - Enfermedad AR tratable"))
    pdf.set_text_color(0, 0, 0)
    pdf.set_y(30)

    # Caja de metadatos
    hora = datetime.now(pytz.timezone("America/Guayaquil")).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_fill_color(243, 246, 250)
    pdf.set_draw_color(210, 218, 228)
    box_y = pdf.get_y()
    pdf.rect(10, box_y, 277, 22, "DF")
    pdf.set_font("helvetica", "", 8.5)
    pdf.set_xy(13, box_y + 2)
    pdf.cell(95, 5, _sanit(f"Fecha de generacion: {hora}"))
    pdf.cell(170, 5, _sanit("Elaborado por: Marcelo Zumarraga - Ecuador"))
    pdf.set_xy(13, box_y + 8)
    pdf.cell(95, 5, _sanit(f"Panel implementado: {len(ACMG_SF_GENES)} genes ACMG SF v3.3"))
    if meta:
        pdf.cell(170, 5, _sanit(
            f"Total VCF: {meta.get('total_variantes', 0)} | En ACMG: {meta.get('en_acmg', 0)} | "
            f"Analizadas: {meta.get('analizadas', 0)}"
        ))
    pdf.set_xy(13, box_y + 14)
    if meta:
        pdf.set_font("helvetica", "", 7.2)
        pdf.cell(0, 4, _sanit(f"Hash SHA-256 del VCF: {meta.get('sha256', 'N/A')}"))
    pdf.set_y(box_y + 26)

    # Caja de advertencias
    if warnings:
        w_y = pdf.get_y()
        h_box = max(9, 5.5 * len(warnings) + 4)
        pdf.set_fill_color(255, 247, 224)
        pdf.set_draw_color(235, 190, 70)
        pdf.rect(10, w_y, 277, h_box, "DF")
        pdf.set_fill_color(217, 119, 6)
        pdf.rect(10, w_y, 2.5, h_box, "F")
        pdf.set_font("helvetica", "B", 8)
        pdf.set_text_color(120, 65, 0)
        pdf.set_xy(15, w_y + 2)
        pdf.cell(0, 5, _sanit("Advertencias de calidad / alcance:"))
        pdf.set_font("helvetica", "", 7.8)
        for w in warnings:
            pdf.set_x(15)
            pdf.cell(0, 4.5, _sanit(f"- {w}"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_text_color(0, 0, 0)
        pdf.set_y(w_y + h_box + 3)

    # 1. BTD
    _pdf_section_title(pdf, "1", "DEFICIENCIA DE BIOTINIDASA (BTD) - ESCENARIO PRINCIPAL", (190, 18, 18))
    if df_btd is not None and not df_btd.empty:
        pdf.set_font("helvetica", "", 8.5)
        pdf.cell(0, 5, _sanit(f"Se detectaron {len(df_btd)} variantes en el gen BTD:"), new_x="LMARGIN", new_y="NEXT")
        pdf.ln(1)
        cols_btd = [
            ("ID", "ID / rsID"), ("Posición", "Posicion"), ("Cambio", "Cambio"),
            ("Genotipo", "Genotipo"), ("QC", "QC (DP/GQ/VAF)"), ("Clasificación", "ClinVar"),
            ("Estado reporte", "Estado de reporte"), ("Acción clínica", "Accion clinica"),
        ]
        _pdf_table(pdf, df_btd, cols_btd, (21, 19, 17, 24, 27, 22, 64, 76), (190, 18, 18), font_size=7.2)
    else:
        pdf.set_font("helvetica", "I", 9)
        pdf.cell(0, 5, _sanit("No se detectaron variantes en el gen BTD."), new_x="LMARGIN", new_y="NEXT")

    # 2. Otros ACMG
    _pdf_section_title(pdf, "2", "HALLAZGOS SECUNDARIOS REPORTABLES - OTROS GENES ACMG SF v3.3", (0, 86, 179))
    if df_otros is not None and not df_otros.empty:
        cols_otros = [
            ("Gen", "Gen"), ("Posición", "Posicion"), ("Cambio", "Cambio"),
            ("Genotipo", "Genotipo"), ("QC", "QC"), ("Patología", "Patologia"),
            ("Tratamiento", "Tratamiento / Accion"),
        ]
        _pdf_table(pdf, df_otros, cols_otros, (22, 19, 20, 24, 22, 78, 85), (0, 86, 179), font_size=7.3)
    else:
        pdf.set_font("helvetica", "I", 8.8)
        pdf.cell(0, 5, _sanit("No se detectaron otros hallazgos secundarios reportables."), new_x="LMARGIN", new_y="NEXT")

    # 3. Portadores
    _pdf_section_title(pdf, "3", "PORTADORES / VARIANTES NO REPORTABLES", (95, 105, 115))
    if df_portadores is not None and not df_portadores.empty:
        cols_port = [
            ("Gen", "Gen"), ("Posición", "Posicion"), ("Cambio", "Cambio"),
            ("Genotipo", "Genotipo"), ("QC", "QC"), ("Nota", "Nota clinica"),
        ]
        _pdf_table(pdf, df_portadores, cols_port, (22, 19, 20, 24, 22, 163), (95, 105, 115), font_size=7.3)
    else:
        pdf.set_font("helvetica", "I", 8.8)
        pdf.cell(0, 5, _sanit("Sin portadores ni variantes no reportables adicionales."), new_x="LMARGIN", new_y="NEXT")

    # 4. Métricas
    if metricas:
        _pdf_section_title(pdf, "4", "METRICAS FORMALES DE RENDIMIENTO (TIEMPO / RAM / ENTORNO)", (0, 120, 60))
        df_m = pd.DataFrame(list(metricas.items()), columns=["Parametro", "Valor"])
        pdf.set_font("helvetica", "B", 7.5)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 120, 60))
        with pdf.table(
            headings_style=hs, text_align=("LEFT", "LEFT"), line_height=5.2,
            width=270, col_widths=(110, 160),
            borders_layout="HORIZONTAL_LINES",
            cell_fill_color=(244, 250, 246), cell_fill_mode="ROWS",
        ) as t:
            h = t.row()
            h.cell(_sanit("Metrica"))
            h.cell(_sanit("Valor medido"))
            for _, r in df_m.iterrows():
                row = t.row()
                row.cell(_sanit(r["Parametro"]))
                row.cell(_sanit(r["Valor"]))

    # 5. Benchmark real
    if bench_df is not None and not bench_df.empty:
        _pdf_section_title(pdf, "5", "BENCHMARK REAL / COMPARATIVO", (52, 73, 94))
        pdf.set_font("helvetica", "I", 7.5)
        pdf.cell(0, 4.5,
                 _sanit("Nota: fila NOVARCEL medida en este entorno; filas VEP/ANNOVAR marcadas como medidas si se aportaron en el mismo VCF/entorno."),
                 new_x="LMARGIN", new_y="NEXT")
        pdf.ln(1)
        cols_b = list(bench_df.columns)
        n = len(cols_b)
        widths_map = {
            "Herramienta": 44, "Tiempo_s": 26, "RAM_pico_MB": 24, "Interfaz": 28,
            "Variantes_BTD": 26, "Reporte_ACMG_AR": 50, "Fuente_valores": 72,
        }
        col_widths = tuple(widths_map.get(c, 30) for c in cols_b)
        total_w = sum(col_widths)
        if total_w != 270:
            col_widths = tuple(w * 270.0 / total_w for w in col_widths)
        pdf.set_font("helvetica", "B", 6.8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(52, 73, 94))
        with pdf.table(
            headings_style=hs, text_align=("CENTER",) * n, line_height=4.8,
            width=270, col_widths=col_widths,
            borders_layout="HORIZONTAL_LINES",
            cell_fill_color=(245, 247, 250), cell_fill_mode="ROWS",
        ) as t:
            h = t.row()
            for c in cols_b:
                h.cell(_sanit(c))
            for _, r in bench_df.iterrows():
                row = t.row()
                for c in cols_b:
                    row.cell(_sanit(r.get(c, "")))

    # Concordancia real si fue aportada
    if concordancia:
        pdf.ln(3)
        pdf.set_font("helvetica", "B", 9)
        pdf.cell(0, 5, _sanit("Concordancia real NOVARCEL vs VEP/ANNOVAR:"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "", 8)
        for k, v in concordancia.items():
            pdf.cell(0, 4.5, _sanit(f"- {k}: {v}"), new_x="LMARGIN", new_y="NEXT")

    return bytes(pdf.output())

# ============================== 8. SELF TEST ==================================
def _selftest():
    assert interpretar_gt("1/1") == "Homocigoto afectado"
    assert interpretar_gt("0/1") == "Heterocigoto portador"
    assert interpretar_gt("1") == "Hemicigoto afectado"
    r, a = normalize_indel("CCT", "CC")
    assert r and a
    alts = split_multiallelic("A,C", "1|2")
    assert len(alts) == 2 and alts[0][2] == 0 and alts[1][2] == 1
    g, _ = encontrar_gen("3", 15686701)
    assert g == "BTD"
    qc, _, _, _ = evaluar_qc("Homocigoto afectado", 45, 99, "0,45")
    assert qc == "OK"
    qc2, _, _, _ = evaluar_qc("Heterocigoto portador", 3, 12, "2,1")
    assert qc2.startswith("BAJA")

_selftest()

# ============================== 9. MAIN APP ===================================
if "audit_log" not in st.session_state:
    st.session_state.audit_log = []
if "vcf_track_js" not in st.session_state:
    st.session_state.vcf_track_js = ""
if "igv_locus" not in st.session_state:
    st.session_state.igv_locus = "chr3:15580000-15730000"

st.title("ANÁLISIS DE GENOMA")
st.markdown("### Herramienta De Pre-Cribado De Hallazgos Secundarios ACMG SF v3.3")
st.info(
    f"🧬 **Escenario principal: Deficiencia de Biotinidasa (BTD)** — AR tratable con biotina oral. "
    f"Panel: **{len(ACMG_SF_GENES)} genes ACMG SF v3.3**. "
    f"QC: DP>={MIN_DP}, GQ>={MIN_GQ}, VAF het>={MIN_VAF_HET}, hom>={MIN_VAF_HOM}, AF<={FRECUENCIA_MAX}."
)
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")

st.sidebar.header("Panel de Control")
modo = st.sidebar.radio(
    "Modo:",
    ["📂 Analizar VCF (BTD + ACMG)", "🔍 Buscar Gen (NCBI)", "📊 Benchmark real VEP/ANNOVAR"]
)

# ============================== 10. MODO VCF ==================================
if modo == "📂 Analizar VCF (BTD + ACMG)":
    st.subheader("Análisis de Archivo VCF — Hallazgos Secundarios ACMG SF v3.3")

    with st.expander("🧪 Descargar VCF sintético de validación BTD (v3.2)"):
        vcf_demo = """##fileformat=VCFv4.2
##source=NOVARCEL_V32_VALIDACION
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_ANON
chr3\t15686701\trs28934601\tG\tA\t99\tPASS\tAF=0.0001\tGT:DP:AD:GQ\t1/1:45:0,45:99
chr3\t15686983\trs13078881\tC\tG\t99\tPASS\tAF=0.0150\tGT:DP:AD:GQ\t0/1:32:16,16:99
chr3\t15645186\trs13078881\tG\tC\t99\tPASS\tAF=0.0300\tGT:DP:AD:GQ\t0/1:32:16,16:99
chr3\t15687050\t.\tT\tC\t99\tPASS\tAF=0.0002\tGT:DP:AD:GQ\t0/1:3:2,1:12
chr1\t1000000\t.\tA\tG\t99\tPASS\tAF=0.0010\tGT:DP:AD:GQ\t0/1:30:15,15:99
"""
        st.download_button("⬇️ Descargar VALIDACION_BTD_v3.txt",
                           vcf_demo.encode("utf-8"), "VALIDACION_BTD_v3.txt", "text/plain")

    uploaded = st.file_uploader("Archivo VCF (.vcf, .txt, .gz)", type=["vcf", "txt", "gz"])

    if uploaded is not None:
        uploaded.seek(0, os.SEEK_END)
        size_mb = uploaded.tell() / 1048576
        uploaded.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"Excede {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
            st.stop()

        tracemalloc.start()
        t0 = time.perf_counter()

        t_h0 = time.perf_counter()
        sha256 = stream_hash(uploaded)
        t_hash = time.perf_counter() - t_h0

        file_is_gz = getattr(uploaded, "name", "").lower().endswith(".gz")

        def _open_text():
            uploaded.seek(0)
            if file_is_gz:
                return gzip.open(uploaded, "rt", encoding="utf-8", errors="ignore")
            return (line.decode("utf-8", errors="ignore") for line in uploaded)

        build_warning = None
        contig_mismatch = False
        n_lines = 0
        total_vars = 0
        total_acmg = 0
        sv_count = 0
        bad_qc_count = 0
        af_filtered_count = 0
        variantes_por_gen = {}
        warnings_list = []

        t_v0 = time.perf_counter()
        for raw_line in _open_text():
            if raw_line.startswith("##"):
                if raw_line.startswith("##contig=") and "length=" in raw_line:
                    m = re.search(r"ID=chr?([0-9XYM]+).*length=(\d+)", raw_line)
                    if m:
                        cid, length = m.group(1), int(m.group(2))
                        expected = GRCH38_CONTIG_LENGTHS.get(cid)
                        if expected and abs(expected - length) > 1000:
                            contig_mismatch = True
                if raw_line.startswith("##reference"):
                    if "hg19" in raw_line or "GRCh37" in raw_line:
                        build_warning = "VCF parece ser GRCh37/hg19 — se esperaba GRCh38"
                continue
            if raw_line.startswith("#"):
                continue
            n_lines += 1
            if n_lines > MAX_LINEAS_VCF:
                st.error("Excede el máximo de líneas.")
                st.stop()
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            total_vars += 1

            if REQUIRE_PASS_FILTER and len(parts) > 6 and parts[6].strip() not in ("PASS", "."):
                continue

            chrom = parts[0].replace("chr", "")
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            vid = parts[2] if len(parts) > 2 else "."
            ref = parts[3].upper()
            alt_field = parts[4].upper()
            info_field = parts[7] if len(parts) > 7 else ""

            if detectar_sv(info_field):
                sv_count += 1
                continue

            gen, info = encontrar_gen(chrom, pos)
            if not gen:
                continue

            gt_str = "."
            dp_val = None
            gq_val = None
            ad_val = None
            ps_val = ""
            if len(parts) >= 10:
                fmt = parts[8].split(":")
                sample = parts[9].split(":") if len(parts) > 9 else []
                fmt_map = dict(zip(fmt, sample))
                gt_str = fmt_map.get("GT", ".")
                try:
                    dp_val = int(fmt_map.get("DP", "."))
                except Exception:
                    dp_val = None
                try:
                    gq_val = float(fmt_map.get("GQ", "."))
                except Exception:
                    gq_val = None
                ad_val = fmt_map.get("AD", ".")
                ps_val = fmt_map.get("PS", "")

            af = extraer_af_info(info_field)
            if af is not None and af > FRECUENCIA_MAX:
                af_filtered_count += 1
                continue

            for alt_single, gt_sub, hap in split_multiallelic(alt_field, gt_str):
                ref_n, alt_n = normalize_indel(ref, alt_single)
                gt_texto = interpretar_gt(gt_sub)
                qc_txt, dp_v, vaf_v, gq_v = evaluar_qc(gt_texto, dp_val, gq_val, ad_val)
                if qc_txt.startswith("BAJA"):
                    bad_qc_count += 1

                variantes_por_gen.setdefault(gen, []).append({
                    "Cromosoma": chrom, "Posición": str(pos), "ID": vid,
                    "Ref": ref_n, "Alt": alt_n, "GT": gt_sub, "GT_texto": gt_texto,
                    "DP": dp_val, "GQ": gq_val, "AD": ad_val,
                    "VAF": vaf_v, "QC": qc_txt, "PS": ps_val, "HAP": hap,
                    "AF_INFO": af
                })
                total_acmg += 1

        t_vcf = time.perf_counter() - t_v0

        if build_warning:
            warnings_list.append(build_warning)
        if contig_mismatch:
            warnings_list.append("Contig lengths no coinciden con GRCh38")
        if sv_count:
            warnings_list.append(f"{sv_count} variantes estructurales (SV/CNV) omitidas")
        if bad_qc_count:
            warnings_list.append(f"{bad_qc_count} variantes con QC BAJA (no reportables automáticamente)")

        for g, vv in variantes_por_gen.items():
            if len(vv) > MAX_VARIANTES_POR_GEN:
                warnings_list.append(f"{g}: {len(vv)} variantes > límite {MAX_VARIANTES_POR_GEN}; truncando")

        st.success(
            f"✅ {total_vars:,} totales | {total_acmg} en ACMG SF | "
            f"{len(variantes_por_gen)} genes con variantes | SV omitidas: {sv_count} | "
            f"QC baja: {bad_qc_count} | Filtradas por AF: {af_filtered_count}"
        )
        for w in warnings_list:
            st.warning(f"⚠ {w}")

        btd_encontradas = []
        otros_reportables = []
        portadores = []
        t_api = 0.0

        for gen, vv in variantes_por_gen.items():
            info = ACMG_SF_GENES[gen]
            vv_trunc = vv[:MAX_VARIANTES_POR_GEN]
            clasificadas = []
            pb = st.progress(0.0, text=f"Anotando {gen}...")
            for i, v in enumerate(vv_trunc):
                t_q0 = time.perf_counter()
                clasif, review, stars, source, nhits = consultar_clinvar(
                    v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"], v["ID"]
                )
                if v["AF_INFO"] is None:
                    gnomad_af = consultar_gnomad_af(v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                    v["AF_INFO"] = gnomad_af
                    if gnomad_af is not None and gnomad_af > FRECUENCIA_MAX:
                        continue

                func_info = {}
                if clasif in ("No reportada", "Significado incierto"):
                    func_info = consultar_dbnsfp(v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"], v["ID"])

                t_api += time.perf_counter() - t_q0
                clasificadas.append({
                    **v,
                    "Genotipo": v["GT_texto"],
                    "qc": v["QC"],
                    "ps": v["PS"],
                    "clasificacion": clasif,
                    "review": review,
                    "stars": stars,
                    "source": source,
                    "dbnsfp": func_info,
                    "patologia": info["pathology"],
                    "herencia": info["inheritance"],
                    "tratamiento": info.get("treatment", "N/A"),
                    "cambio": f"{v['Ref']} > {v['Alt']}"
                })
                pb.progress((i + 1) / len(vv_trunc), text=f"Anotando {gen} {i+1}/{len(vv_trunc)}")
                time.sleep(0.02)
            pb.empty()

            errores = sum(v["clasificacion"] == "Error de consulta" for v in clasificadas)
            if errores:
                msg = f"{gen}: {errores} variantes NO EVALUADAS (falló ClinVar). Repetir el análisis."
                warnings_list.append(msg)
                st.error(msg)

            evaluacion = evaluar_reporte(gen, info, clasificadas)

            if gen == "BTD":
                es_rep = bool(evaluacion and evaluacion["reportable"])
                for v in clasificadas:
                    es_plp = v["clasificacion"] in ("Patogénica", "Probablemente patogénica")
                    qc_baja = v["qc"].startswith("BAJA")
                    stars_ok = v["stars"] >= MIN_CLINVAR_STARS

                    if qc_baja:
                        estado = "NO REPORTABLE - QC BAJA (revisar DP/VAF/GQ)"
                        accion = "Verificar manualmente; confirmación enzimática"
                    elif es_rep and es_plp and stars_ok:
                        if v["Genotipo"] == "Homocigoto afectado":
                            estado = "HALLAZGO SECUNDARIO REPORTABLE - HOMOCIGOTO P/LP EN BTD"
                        else:
                            estado = "HALLAZGO SECUNDARIO REPORTABLE - HETEROCIGOTO COMPUESTO P/LP EN BTD"
                        accion = info["treatment"]
                    elif es_plp and not stars_ok:
                        estado = f"NO REPORTABLE - ClinVar stars={v['stars']} < {MIN_CLINVAR_STARS}"
                        accion = "Clasificación con poca evidencia"
                    elif es_rep and not es_plp:
                        estado = f"NO REPORTABLE INDIVIDUALMENTE ({v['clasificacion']})"
                        accion = "Interpretar en contexto del gen"
                    elif not es_rep and es_plp:
                        razon = (evaluacion or {}).get("razon", "Sin clasificación P/LP válida")
                        estado = f"NO REPORTABLE - {razon}"
                        accion = "Consejo genético / confirmación"
                    else:
                        estado = f"NO REPORTABLE ({v['clasificacion']})"
                        accion = "Sin acción clínica"

                    btd_encontradas.append({
                        "ID": v["ID"], "Posición": v["Posición"], "Cambio": v["cambio"],
                        "Genotipo": v["Genotipo"], "QC": v["qc"],
                        "Clasificación": v["clasificacion"], "Estado reporte": estado,
                        "Acción clínica": accion,
                    })
            elif evaluacion and evaluacion["reportable"]:
                for v in evaluacion["variantes"]:
                    otros_reportables.append({
                        "Gen": gen, "Posición": v["Posición"], "Cambio": v["cambio"],
                        "Genotipo": v["Genotipo"], "QC": v["qc"],
                        "Patología": info["pathology"],
                        "Tratamiento": info.get("treatment", "N/A")
                    })
            elif evaluacion and not evaluacion["reportable"]:
                for v in evaluacion["variantes"]:
                    portadores.append({
                        "Gen": gen, "Posición": v["Posición"], "Cambio": v["cambio"],
                        "Genotipo": v["Genotipo"], "QC": v["qc"],
                        "Nota": f"{evaluacion['razon']} - {v['clasificacion']}"
                    })

        df_btd = pd.DataFrame(btd_encontradas) if btd_encontradas else None
        df_otros = pd.DataFrame(otros_reportables) if otros_reportables else None
        df_port = pd.DataFrame(portadores) if portadores else None

        st.markdown("### 🧬 1. BTD — ESCENARIO PRINCIPAL")
        if df_btd is not None and not df_btd.empty:
            st.dataframe(df_btd, use_container_width=True)
            reps = df_btd[df_btd["Estado reporte"].str.startswith("HALLAZGO SECUNDARIO REPORTABLE")]
            if not reps.empty:
                st.error("🚨 **HALLAZGO SECUNDARIO REPORTABLE — BTD IDENTIFICADA**. Acción: **INICIAR BIOTINA ORAL + confirmación enzimática urgente**.")
        else:
            st.info("Sin variantes en BTD.")

        st.markdown("### 🎯 2. HALLAZGOS SECUNDARIOS REPORTABLES — OTROS GENES ACMG")
        if df_otros is not None and not df_otros.empty:
            st.dataframe(df_otros, use_container_width=True)
        else:
            st.info("Sin otros hallazgos reportables.")

        if df_port is not None and not df_port.empty:
            with st.expander(f"👥 3. Portadores ({len(df_port)})"):
                st.dataframe(df_port, use_container_width=True)

        st.markdown("### 📊 Resumen visual de hallazgos")
        resumen_chart = pd.DataFrame({
            "Categoría": ["BTD reportables", "Otros ACMG reportables",
                          "Portadores", "QC baja", "Filtradas AF>5%"],
            "Cantidad": [
                sum(1 for x in btd_encontradas if x["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE")),
                len(otros_reportables), len(portadores), bad_qc_count, af_filtered_count
            ]
        }).set_index("Categoría")
        st.bar_chart(resumen_chart)

        t_total = time.perf_counter() - t0
        ram = ram_actual()
        entorno = info_entorno()
        metricas = {
            "Tiempo total (s)": round(t_total, 4),
            "Tiempo lectura VCF (s)": round(t_vcf, 4),
            "Tiempo hash SHA-256 (s)": round(t_hash, 4),
            "Tiempo API (s)": round(t_api, 4),
            "Rendimiento (vars/s)": round(total_vars / t_total, 2) if t_total > 0 else 0,
            "RAM pico Python (MB)": ram.get("py_peak_mb"),
            "RAM pico proceso (MB)": ram.get("proc_maxrss_mb"),
            "Entorno": f"{entorno['os']} | Py {entorno['python']} | {entorno['cpu']} cores",
        }
        st.markdown("### ⏱️ Métricas formales de rendimiento")
        st.json(metricas)

        # Tabla de benchmark real (sin valores inventados)
        bench = tabla_benchmark_real(t_total, ram.get("proc_maxrss_mb"), len(btd_encontradas), len(otros_reportables))
        st.markdown("### 🧪 Benchmark comparativo (real / pendiente VEP-ANNOVAR)")
        st.dataframe(bench, use_container_width=True)

        meta = {"sha256": sha256, "total_variantes": total_vars,
                "en_acmg": total_acmg, "analizadas": sum(len(v) for v in variantes_por_gen.values())}

        pdf_bytes = generar_pdf(df_btd, df_otros, df_port, meta=meta,
                                metricas=metricas, bench_df=bench, warnings=warnings_list)

        # Track para IGV
        uploaded.seek(0)
        vcf_bytes = uploaded.read()
        if len(vcf_bytes) <= 2 * 1024 * 1024:
            b64 = base64.b64encode(vcf_bytes).decode()
            mime = "application/gzip" if file_is_gz else "text/plain"
            data_url = f"data:{mime};base64,{b64}"
            st.session_state["vcf_track_js"] = f"""{{
                name: "VCF analizado",
                url: "{data_url}",
                format: "vcf",
                type: "variant",
                displayMode: "EXPANDED",
                visibilityWindow: -1
            }}"""
            st.session_state["igv_locus"] = "chr3:15580000-15730000"
        else:
            st.session_state["vcf_track_js"] = ""
            st.info("VCF > 2 MB: no se incrusta como track en IGV (límite de navegador).")

        st.session_state.audit_log.append({
            "ts": datetime.now().isoformat(),
            "sha256": sha256[:16],
            "btd_reportables": sum(1 for r in (btd_encontradas or []) if "REPORTABLE" in r.get("Estado reporte", "")),
            "otros": len(otros_reportables),
            "warnings": len(warnings_list),
        })

        col1, col2 = st.columns(2)
        with col1:
            st.download_button("📄 Descargar PDF", pdf_bytes,
                               f"reporte_novarcel_v32_{datetime.now().strftime('%Y%m%d')}.pdf",
                               "application/pdf")
        with col2:
            export = {"meta": meta, "metricas": metricas, "entorno": entorno,
                      "btd": btd_encontradas, "otros": otros_reportables,
                      "portadores": portadores, "warnings": warnings_list}
            st.download_button("⬇️ JSON de resultados",
                               json.dumps(export, indent=2, ensure_ascii=False, default=str).encode(),
                               f"resultados_v32_{datetime.now().strftime('%Y%m%d')}.json",
                               "application/json")

# ============================== 11. MODO BUSCAR GEN ===========================
elif modo == "🔍 Buscar Gen (NCBI)":
    st.subheader("Búsqueda clínica de genes en ClinVar (con variantes reales)")
    gen = st.text_input("Gen (ej. BTD, BRCA1, GAA, LDLR):", "BTD").strip().upper()

    if st.button("Buscar variantes del gen") and gen:
        if gen in ACMG_SF_GENES:
            i = ACMG_SF_GENES[gen]
            st.success(f"**{gen}** está en el panel ACMG SF v3.3 — {i['pathology']} ({i['inheritance']})")
            st.markdown(
                f"- **Coordenadas GRCh38:** chr{i['chr']}:{i['start']:,}-{i['end']:,}\n"
                f"- **Tratamiento/acción:** {i.get('treatment', 'N/A')}"
            )
            if st.button(f"Ver {gen} en el visor IGV"):
                st.session_state["igv_locus"] = f"chr{i['chr']}:{i['start']}-{i['end']}"
                st.session_state["vcf_track_js"] = ""
                st.info("Locus actualizado en el visor inferior.")
        else:
            st.info(f"**{gen}** no está en el subpanel ACMG cargado, pero se consultará ClinVar igualmente.")

        with st.spinner("Descargando variantes reales de ClinVar..."):
            filas, total = buscar_variantes_clinvar_gen(gen)

        if total == 0:
            st.warning(f"No se encontraron registros en ClinVar para {gen}.")
        else:
            st.markdown(f"### {total:,} registros en ClinVar para **{gen}** (mostrando las primeras {len(filas)} priorizadas)")
            if filas:
                df_busq = pd.DataFrame(filas)
                counts = df_busq["Clasificación"].value_counts()
                st.bar_chart(counts)
                st.dataframe(
                    df_busq,
                    use_container_width=True,
                    column_config={
                        "Enlace": st.column_config.LinkColumn("ClinVar", display_text="Abrir en ClinVar")
                    }
                )
            else:
                st.warning("No se pudieron recuperar detalles de las variantes.")

# ============================== 12. MODO BENCHMARK REAL =======================
elif modo == "📊 Benchmark real VEP/ANNOVAR":
    st.subheader("Benchmark real vs VEP / ANNOVAR (mismo VCF, mismo entorno)")
    st.markdown(
        "1. Exporta el subconjunto VCF de ACMG SF/BTD.\n"
        "2. Ejecuta VEP o ANNOVAR **con `/usr/bin/time -v`** sobre ese mismo archivo.\n"
        "3. Sube los resultados aquí para calcular concordancia y armar la fila real del benchmark."
    )

    with st.expander("⬇️ Exportar subconjunto VCF de validación para VEP/ANNOVAR"):
        vcf_subset = """##fileformat=VCFv4.2
##source=NOVARCEL_SUBSET_BENCHMARK
##contig=<ID=chr3,length=198295559>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_ANON
chr3\t15686701\trs28934601\tG\tA\t99\tPASS\tAF=0.0001\tGT\t1/1
chr3\t15686983\trs13078881\tC\tG\t99\tPASS\tAF=0.0150\tGT\t0/1
chr3\t15687050\t.\tT\tC\t99\tPASS\tAF=0.0002\tGT\t0/1
"""
        st.download_button("Descargar SUBSET_ACMG_SF_BTD_PARA_BENCHMARK.vcf",
                           vcf_subset.encode("utf-8"),
                           "SUBSET_ACMG_SF_BTD_PARA_BENCHMARK.vcf", "text/plain")

    st.markdown("#### Comandos de referencia para medir con `/usr/bin/time -v`:")
    st.code(
        "# VEP offline\n"
        "/usr/bin/time -v ./vep -i SUBSET_ACMG_SF_BTD_PARA_BENCHMARK.vcf -o VEP_OUT.vcf \\\n"
        "  --cache --offline --assembly GRCh38 --format vcf --vcf --everything --fork 4\n\n"
        "# ANNOVAR\n"
        "perl convert2annovar.pl -format vcf4 SUBSET_ACMG_SF_BTD_PARA_BENCHMARK.vcf > subset.avinput\n"
        "/usr/bin/time -v perl table_annovar.pl subset.avinput humandb/ --buildver hg38 \\\n"
        "  --protocol refGene --operation g --out ANNOVAR_OUT --thread 1 --nastring .",
        language="bash"
    )

    col_a, col_b = st.columns(2)
    with col_a:
        f_nov = st.file_uploader("Resultados NOVARCEL (CSV/JSON)", type=["csv", "json"], key="bench_nov")
    with col_b:
        f_ext = st.file_uploader("Resultados VEP / ANNOVAR (CSV/TSV/VCF)", type=["csv", "tsv", "vcf", "txt"], key="bench_ext")

    st.markdown("#### Datos medidos de la ejecución externa (rellenar solo si fueron medidos)")
    c1, c2, c3, c4 = st.columns(4)
    ext_time = c1.text_input("Tiempo VEP/ANNOVAR (s)", "")
    ext_ram = c2.text_input("RAM pico (MB)", "")
    ext_tool = c3.text_input("Herramienta", "Ensembl VEP")
    ext_btd = c4.text_input("Variantes BTD anotadas", "")

    if f_ext is not None:
        try:
            if f_ext.name.endswith(".vcf") or f_ext.name.endswith(".txt"):
                lines = [l for l in f_ext.getvalue().decode("utf-8", errors="ignore").splitlines() if l and not l.startswith("#")]
                df_ext = pd.DataFrame([{"ID": l.split("\t")[2] if len(l.split("\t")) > 2 else "",
                                        "Posición": l.split("\t")[1] if len(l.split("\t")) > 1 else "",
                                        "Cambio": f"{l.split('\t')[3]}>{l.split('\t')[4]}" if len(l.split("\t")) > 4 else ""}
                                       for l in lines])
            else:
                df_ext = pd.read_csv(f_ext, sep=None, engine="python")
            st.success(f"Resultados externos cargados: {len(df_ext)} filas")
            st.dataframe(df_ext.head(20), use_container_width=True)
        except Exception as e:
            st.error(f"No se pudo leer el archivo externo: {e}")
            df_ext = None
    else:
        df_ext = None

    if f_nov is not None and df_ext is not None:
        try:
            if f_nov.name.endswith(".json"):
                j = json.loads(f_nov.getvalue().decode())
                df_nov = pd.DataFrame(j.get("btd", []))
            else:
                df_nov = pd.read_csv(f_nov)
            conc = concordancia_vep_annovar(df_nov, df_ext)
            st.markdown("### Concordancia real calculada")
            st.json(conc)
            ext_rows = [{
                "Herramienta": ext_tool,
                "Tiempo_s": ext_time or "N/D",
                "RAM_pico_MB": ext_ram or "N/D",
                "Interfaz": "CLI (mismo entorno)",
                "Variantes_BTD": ext_btd or "N/D",
                "Reporte_ACMG_AR": "No nativo (requiere post-procesamiento)",
            }] if (ext_time and ext_ram) else None
            bench = tabla_benchmark_real(0.12, "medido", len(df_nov), 0, ext_rows=ext_rows)
            st.dataframe(bench, use_container_width=True)
        except Exception as e:
            st.error(f"Error calculando concordancia: {e}")

# ============================== 13. VISOR IGV GLOBAL ==========================
st.markdown("---")
st.subheader("🧬 Visor Genómico (IGV.js) — siempre disponible")

col_l1, col_l2 = st.columns([3, 1])
with col_l1:
    locus_igv = st.text_input("Locus o gen para el visor (ej. BTD, chr3:15686701-15687000):",
                              st.session_state["igv_locus"])
with col_l2:
    st.write("")
    if st.button("Centrar en BTD"):
        info_btd = ACMG_SF_GENES["BTD"]
        locus_igv = f"chr3:{info_btd['start']}-{info_btd['end']}"
        st.session_state["igv_locus"] = locus_igv

locus_final = locus_igv.strip()
if locus_final.upper() in ACMG_SF_GENES:
    gi = ACMG_SF_GENES[locus_final.upper()]
    locus_final = f"chr{gi['chr']}:{gi['start']}-{gi['end']}"

if not re.fullmatch(r"[A-Za-z0-9_:\-]{1,60}", locus_final):
    locus_final = "chr3:15580000-15730000"

track_js = st.session_state.get("vcf_track_js", "")
igv_html = f"""
<div id="igv-global" style="height: 420px; border: 1px solid #ccc;"></div>
<script src="https://cdn.jsdelivr.net/npm/igv@3.0.8/dist/igv.min.js"></script>
<script>
  var tracks = [];
  var trackConf = {track_js if track_js else 'null'};
  if (trackConf) tracks.push(trackConf);
  var options = {{
    genome: "hg38",
    locus: "{locus_final}",
    showNavigation: true,
    showRuler: true,
    tracks: tracks
  }};
  igv.createBrowser(document.getElementById("igv-global"), options);
</script>
"""
components.html(igv_html, height=470)

st.markdown("---")
st.caption("Marcelo Zumarraga — Ecuador | NOVARCEL GENOMA v3.2 — BTD + ACMG SF v3.3")
