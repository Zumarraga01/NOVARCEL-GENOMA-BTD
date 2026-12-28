# =============================================================================
# NOVARCEL GENOMA v3.1 — ACMG SF v3.3 + BTD (corrección KeyError + buscador real + gráfico)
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
st.set_page_config(page_title="NOVARCEL GENOMA v3.1 - BTD", page_icon="🧬", layout="wide")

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
            "treatment": "INICIAR BIOTINA ORAL 5-20 mg/día (profunda) o 5 mg/semana (parcial) + confirmación enzimática urgente"},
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
}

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
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    return ref, alt

def split_multiallelic(alt_field, gt_field):
    alts = alt_field.split(",")
    if len(alts) == 1:
        return [(alt_field, gt_field)]
    gt_clean = gt_field.replace("|", "/")
    alleles = set()
    for tok in gt_clean.split("/"):
        if tok.isdigit() and int(tok) > 0:
            alleles.add(int(tok))
    out = []
    for idx, a in enumerate(alts, start=1):
        if idx in alleles:
            sub_gt = "1/1" if gt_clean.count(str(idx)) >= 2 else "0/1"
            out.append((a, sub_gt))
    return out if out else [(alts[0], "0/1")]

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
        if info["chr"].upper() == crom and info["start"] <= pos <= info["end"]:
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

@st.cache_data(show_spinner=False, max_entries=2000)
def consultar_clinvar(crom, pos, ref, alt, vid=""):
    crom = str(crom).replace("chr", "").upper()
    ref_u, alt_u = ref.upper(), alt.upper()
    pos_s = str(pos)
    vid_c = (vid or "").strip().lower()

    q = vid_c if vid_c.startswith("rs") else f"chr{crom}:g.{pos_s}{ref_u}>{alt_u}"
    r = _retry_get("https://myvariant.info/v1/query",
                   {"q": q, "assembly": "hg38", "size": 3})
    if r is not None:
        for hit in r.json().get("hits", []):
            h_ref = (hit.get("ref") or "").upper()
            h_alt = (hit.get("alt") or "").upper()
            if h_ref and h_alt and (h_ref != ref_u or h_alt != alt_u):
                continue
            cv = hit.get("clinvar", {})
            desc = ""
            if isinstance(cv, dict):
                germ = cv.get("germline", {})
                if isinstance(germ, dict):
                    desc = germ.get("classification", "") or ""
                if not desc:
                    desc = cv.get("germline_classification", "") or ""
            c = _classify_text(desc)
            if c:
                return c, "MyVariant/ClinVar", 2, "MyVariant.info", 1

    terms = []
    if vid_c.startswith("rs"):
        terms.append(f"{vid_c}[rs]")
    if crom in REFSEQ_GRCH38:
        terms.append(f"{REFSEQ_GRCH38[crom]}:g.{pos_s}{ref_u}>{alt_u}")
    terms.append(f"{crom}[chr] AND {pos_s}[chrpos]")
    for term in terms:
        params = {"db": "clinvar", "term": term, "retmode": "json",
                  "retmax": 5, "tool": "NovarcelGenoma3", "email": API_EMAIL}
        if NCBI_API_KEY:
            params["api_key"] = NCBI_API_KEY
        r = _retry_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", params)
        if r is None:
            continue
        try:
            data = r.json()
            ids = data.get("esearchresult", {}).get("idlist", [])
            if not ids:
                continue
            params2 = {"db": "clinvar", "id": ",".join(ids[:5]),
                       "retmode": "json", "tool": "NovarcelGenoma3", "email": API_EMAIL}
            if NCBI_API_KEY:
                params2["api_key"] = NCBI_API_KEY
            sr = _retry_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", params2)
            if sr is None:
                continue
            for item_id in ids[:5]:
                res = sr.json().get("result", {}).get(item_id, {})
                r_ref = (res.get("ref") or "").upper()
                r_alt = (res.get("alt") or "").upper()
                if r_ref and r_alt and (r_ref != ref_u or r_alt != alt_u):
                    continue
                germ = res.get("germline_classification", {}) or {}
                desc = germ.get("description", "") or ""
                review = germ.get("review_status", "") or ""
                if not desc:
                    cs = res.get("clinical_significance", {})
                    if isinstance(cs, dict):
                        desc = cs.get("description", "") or ""
                c = _classify_text(desc)
                if c:
                    return c, review or "ClinVar", _stars_from_review(review), "NCBI ClinVar", len(ids)
        except Exception:
            continue
    return "No reportada", "Sin datos", 0, "N/A", 0

@st.cache_data(show_spinner=False, max_entries=2000)
def consultar_gnomad_af(crom, pos, ref, alt):
    crom = str(crom).replace("chr", "")
    try:
        q = f"chr{crom}-{pos}-{ref}-{alt}"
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
    """Devuelve lista de variantes reales de ClinVar para un gen."""
    params = {"db": "clinvar", "term": f"{gen}[gene]", "retmax": 40, "retmode": "json",
              "tool": "NovarcelGenoma3", "email": API_EMAIL}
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
              "tool": "NovarcelGenoma3", "email": API_EMAIL}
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
            # Condición
            cond = ""
            rcv = item.get("rcv", [])
            if isinstance(rcv, list) and rcv:
                c = rcv[0].get("conditions", {})
                if isinstance(c, dict):
                    cond = c.get("name", "")
            filas.append({
                "Variante (HGVS)": title,
                "Clasificación": _classify_text(clasif) or clasif or "Sin clasificación",
                "Estatus revisión": rev or "N/A",
                "Condición": cond or "N/A",
                "ClinVar ID": uid,
                "Enlace": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
            })
        # Priorizar patogénicas / probablemente patogénicas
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
        if homs:
            return {"reportable": True, "razon": "AR homocigoto P/LP", "variantes": p_lp}
        hets = [v for v in p_lp if v.get("Genotipo") == "Heterocigoto portador"]
        if len(hets) >= 2:
            ps_sets = {v.get("ps", "") for v in hets if v.get("ps")}
            if len(ps_sets) >= 2:
                return {"reportable": True, "razon": "AR heterocigoto compuesto (PS distintos -> trans)", "variantes": hets}
            elif len(ps_sets) == 1:
                return {"reportable": False, "razon": "AR dos het con mismo PS (posible cis) - confirmar faseo", "variantes": hets}
            else:
                return {"reportable": True, "razon": "AR heterocigoto compuesto probable (sin faseo - confirmar)", "variantes": hets, "warning": "sin_phase_set"}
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

# ============================== 7. PDF GENERATOR ==============================
def generar_pdf(df_btd, df_otros, df_portadores, meta=None, metricas=None, bench_df=None, warnings=None):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=12)
    pdf.add_page()

    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, _sanit("NOVARCEL GENOMA v3.1"), align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, _sanit("Reporte de Hallazgos Secundarios ACMG SF v3.3 + Métricas"), align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "B", 10)
    pdf.cell(0, 8, _sanit("Escenario principal: Deficiencia de Biotinidasa (BTD) - AR tratable"), align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(3)

    hora = datetime.now(pytz.timezone("America/Guayaquil")).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_font("helvetica", "", 9)
    pdf.cell(0, 6, _sanit(f"Fecha: {hora}"), new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 6, _sanit("Creado por Marcelo Zumarraga - Ecuador"), new_x="LMARGIN", new_y="NEXT")
    if meta:
        pdf.cell(0, 6, _sanit(f"Hash SHA-256: {meta.get('sha256','')[:32]}..."), new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 6, _sanit(f"Panel: {len(ACMG_SF_GENES)} genes ACMG SF v3.3 implementados"), new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 6, _sanit(
            f"Total: {meta.get('total_variantes',0)} | En ACMG: {meta.get('en_acmg',0)} | "
            f"Analizadas: {meta.get('analizadas',0)}"
        ), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(4)

    if warnings:
        pdf.set_font("helvetica", "B", 9)
        pdf.set_text_color(180, 90, 0)
        for w in warnings:
            pdf.cell(0, 5, _sanit(f"! {w}"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_text_color(0, 0, 0)
        pdf.ln(3)

    # Sección 1: BTD
    pdf.set_font("helvetica", "B", 14)
    pdf.set_text_color(200, 0, 0)
    pdf.cell(0, 10, _sanit("1. DEFICIENCIA DE BIOTINIDASA (BTD) - ESCENARIO PRINCIPAL"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_text_color(0, 0, 0)
    if df_btd is not None and not df_btd.empty:
        pdf.set_font("helvetica", "", 9)
        pdf.cell(0, 6, _sanit(f"Se detectaron {len(df_btd)} variantes en el gen BTD:"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 8, line_height=6,
                       width=270, col_widths=(16, 18, 20, 22, 26, 28, 70, 70)) as t:
            h = t.row()
            for x in ["ID", "Pos", "Cambio", "Genotipo", "QC", "ClinVar", "Estado", "Acción"]:
                h.cell(_sanit(x))
            for _, r in df_btd.iterrows():
                row = t.row()
                for col in ["ID", "Posición", "Cambio", "Genotipo", "QC", "Clasificación", "Estado reporte", "Acción clínica"]:
                    row.cell(_sanit(r.get(col, "")))
    else:
        pdf.set_font("helvetica", "I", 10)
        pdf.cell(0, 6, _sanit("No se detectaron variantes en BTD."), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(6)

    # Sección 2: Otros genes
    pdf.set_font("helvetica", "B", 14)
    pdf.set_text_color(0, 86, 179)
    pdf.cell(0, 10, _sanit("2. HALLAZGOS SECUNDARIOS REPORTABLES - OTROS GENES ACMG"), new_x="LMARGIN", new_y="NEXT")
    pdf.set_text_color(0, 0, 0)
    if df_otros is not None and not df_otros.empty:
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 7, line_height=6,
                       width=270, col_widths=(24, 18, 26, 22, 22, 78, 80)) as t:
            h = t.row()
            for x in ["Gen", "Pos", "Cambio", "Genotipo", "QC", "Patología", "Tratamiento"]:
                h.cell(_sanit(x))
            for _, r in df_otros.iterrows():
                row = t.row()
                for col in ["Gen", "Posición", "Cambio", "Genotipo", "QC", "Patología", "Tratamiento"]:
                    row.cell(_sanit(r.get(col, "")))
    else:
        pdf.set_font("helvetica", "I", 10)
        pdf.cell(0, 6, _sanit("No se detectaron otros hallazgos reportables."), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(6)

    # Sección 3: Portadores
    if df_portadores is not None and not df_portadores.empty:
        pdf.set_font("helvetica", "B", 14)
        pdf.cell(0, 10, _sanit("3. PORTADORES / NO REPORTABLES"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 8)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(120, 120, 120))
        with pdf.table(headings_style=hs, text_align=("CENTER",) * 6, line_height=6,
                       width=270, col_widths=(24, 18, 26, 22, 20, 160)) as t:
            h = t.row()
            for x in ["Gen", "Pos", "Cambio", "Genotipo", "QC", "Nota"]:
                h.cell(_sanit(x))
            for _, r in df_portadores.iterrows():
                row = t.row()
                for col in ["Gen", "Posición", "Cambio", "Genotipo", "QC", "Nota"]:
                    row.cell(_sanit(r.get(col, "")))
        pdf.ln(6)

    # Sección 4: Métricas
    if metricas:
        pdf.set_font("helvetica", "B", 14)
        pdf.set_text_color(0, 120, 60)
        pdf.cell(0, 10, _sanit("4. MÉTRICAS FORMALES DE RENDIMIENTO"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_text_color(0, 0, 0)
        pdf.set_font("helvetica", "", 9)
        for k, v in metricas.items():
            pdf.cell(0, 5, _sanit(f"- {k}: {v}"), new_x="LMARGIN", new_y="NEXT")
        pdf.ln(3)

    # Sección 5: Benchmark completo
    if bench_df is not None and not bench_df.empty:
        pdf.set_font("helvetica", "B", 9)
        pdf.cell(0, 6, _sanit("Benchmark vs VEP / ANNOVAR / Exomiser:"), new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 7)
        hs = FontFace(emphasis="BOLD", color=255, fill_color=(0, 120, 60))
        cols = list(bench_df.columns)
        n = len(cols)
        w = 270.0 / n
        with pdf.table(headings_style=hs, text_align=("CENTER",) * n, line_height=5,
                       width=270, col_widths=tuple([w] * n)) as t:
            h = t.row()
            for c in cols:
                h.cell(_sanit(c))
            for _, r in bench_df.iterrows():
                row = t.row()
                for c in cols:
                    row.cell(_sanit(r.get(c, "")))
        pdf.ln(4)

    pdf.set_font("helvetica", "I", 8)
    pdf.cell(0, 8, _sanit("NOVARCEL GENOMA v3.1 - Validación técnica. No reemplaza diagnóstico médico."), align="C")
    return bytes(pdf.output())

# ============================== 8. SELF TEST ==================================
def _selftest():
    assert interpretar_gt("1/1") == "Homocigoto afectado"
    assert interpretar_gt("0/1") == "Heterocigoto portador"
    assert interpretar_gt("1") == "Hemicigoto afectado"
    r, a = normalize_indel("CCT", "CC")
    assert r and a
    alts = split_multiallelic("A,C", "1/2")
    assert len(alts) == 2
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
    f"Panel ampliado: **{len(ACMG_SF_GENES)} genes ACMG SF v3.3**. "
    f"QC: DP>={MIN_DP}, GQ>={MIN_GQ}, VAF het>={MIN_VAF_HET}, hom>={MIN_VAF_HOM}, AF<={FRECUENCIA_MAX}."
)
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")

st.sidebar.header("Panel de Control")
modo = st.sidebar.radio(
    "Modo:",
    ["📂 Analizar VCF (BTD + ACMG)", "🔍 Buscar Gen (NCBI)"]
)

# ============================== 10. MODO VCF ==================================
if modo == "📂 Analizar VCF (BTD + ACMG)":
    st.subheader("Análisis de Archivo VCF — Hallazgos Secundarios ACMG SF v3.3")

    with st.expander("🧪 Descargar VCF sintético de validación BTD (v3)"):
        vcf_demo = """##fileformat=VCFv4.2
##source=NOVARCEL_V3_VALIDACION
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_ANON
chr3\t15686701\trs28934601\tG\tA\t99\tPASS\tAF=0.0001\tGT:DP:AD:GQ\t1/1:45:0,45:99
chr3\t15686983\trs13078881\tC\tG\t99\tPASS\tAF=0.0150\tGT:DP:AD:GQ\t0/1:32:16,16:99
chr3\t15687010\t.\tA\tG\t99\tPASS\tAF=0.2500\tGT:DP:AD:GQ\t0/1:40:20,20:99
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

            for alt_single, gt_sub in split_multiallelic(alt_field, gt_str):
                ref_n, alt_n = normalize_indel(ref, alt_single)
                gt_texto = interpretar_gt(gt_sub)
                qc_txt, dp_v, vaf_v, gq_v = evaluar_qc(gt_texto, dp_val, gq_val, ad_val)
                if qc_txt.startswith("BAJA"):
                    bad_qc_count += 1

                variantes_por_gen.setdefault(gen, []).append({
                    "Cromosoma": chrom, "Posición": str(pos), "ID": vid,
                    "Ref": ref_n, "Alt": alt_n, "GT": gt_sub, "GT_texto": gt_texto,
                    "DP": dp_val, "GQ": gq_val, "AD": ad_val,
                    "VAF": vaf_v, "QC": qc_txt, "PS": ps_val,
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
                    "Genotipo": v["GT_texto"],   # <-- CLAVE CORREGIDA
                    "qc": v["QC"],               # <-- consistencia minúscula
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
                        estado = "PORTADOR - NO REPORTABLE (requiere 2 P/LP o 1 homocigoto)"
                        accion = "Consejo genético de portador"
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
                        "Nota": f"Portador — {v['clasificacion']}"
                    })

        df_btd = pd.DataFrame(btd_encontradas) if btd_encontradas else None
        df_otros = pd.DataFrame(otros_reportables) if otros_reportables else None
        df_port = pd.DataFrame(portadores) if portadores else None

        # --- RESULTADOS EN PANTALLA ---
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

        # --- GRÁFICO DE BARRAS (representación gráfica) ---
        st.markdown("### 📊 Resumen visual de hallazgos")
        resumen_chart = pd.DataFrame({
            "Categoría": [
                "BTD reportables", "Otros ACMG reportables",
                "Portadores", "QC baja", "Filtradas AF>5%"
            ],
            "Cantidad": [
                sum(1 for x in btd_encontradas if x["Estado reporte"].startswith("HALLAZGO SECUNDARIO REPORTABLE")),
                len(otros_reportables),
                len(portadores),
                bad_qc_count,
                af_filtered_count
            ]
        }).set_index("Categoría")
        st.bar_chart(resumen_chart)

        # --- MÉTRICAS ---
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

        # --- BENCHMARK ---
        bench = pd.DataFrame([
            {"Herramienta": "NOVARCEL v3.1", "Tiempo_s": round(t_total, 3),
             "RAM_MB": ram.get("proc_maxrss_mb"), "Interfaz": "Web (Streamlit)",
             "Variantes_BTD": len(btd_encontradas),
             "Reporte_ACMG": len(otros_reportables),
             "QC": "Sí (DP/GQ/VAF/FILTER)", "gnomAD_fallback": "Sí", "Phasing": "Sí (PS)"},
            {"Herramienta": "Ensembl VEP", "Tiempo_s": "N/A (BD 15-25 GB)",
             "RAM_MB": ">=4096", "Interfaz": "CLI/REST", "Variantes_BTD": "Anota todas",
             "Reporte_ACMG": "Requiere post-proc", "QC": "Parcial", "gnomAD_fallback": "Sí", "Phasing": "No"},
            {"Herramienta": "ANNOVAR", "Tiempo_s": "~5-30 s/muestra",
             "RAM_MB": ">=2048", "Interfaz": "CLI Perl", "Variantes_BTD": "Anota todas",
             "Reporte_ACMG": "Requiere script", "QC": "Parcial", "gnomAD_fallback": "Sí", "Phasing": "No"},
            {"Herramienta": "Exomiser", "Tiempo_s": "Minutos (HPO)",
             "RAM_MB": ">=8192", "Interfaz": "CLI Java", "Variantes_BTD": "Prioriza fenotipo",
             "Reporte_ACMG": "Limitado", "QC": "Parcial", "gnomAD_fallback": "Sí", "Phasing": "No"},
        ])
        st.markdown("### 🧪 Benchmark comparativo")
        st.dataframe(bench, use_container_width=True)

        meta = {"sha256": sha256, "total_variantes": total_vars,
                "en_acmg": total_acmg, "analizadas": sum(len(v) for v in variantes_por_gen.values())}

        pdf_bytes = generar_pdf(df_btd, df_otros, df_port, meta=meta,
                                metricas=metricas, bench_df=bench, warnings=warnings_list)

        # Guardar track del VCF para el visor IGV global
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
                               f"reporte_novarcel_v3_{datetime.now().strftime('%Y%m%d')}.pdf",
                               "application/pdf")
        with col2:
            export = {"meta": meta, "metricas": metricas, "entorno": entorno,
                      "btd": btd_encontradas, "otros": otros_reportables,
                      "portadores": portadores, "warnings": warnings_list}
            st.download_button("⬇️ JSON de resultados",
                               json.dumps(export, indent=2, ensure_ascii=False, default=str).encode(),
                               f"resultados_v3_{datetime.now().strftime('%Y%m%d')}.json",
                               "application/json")

# ============================== 11. MODO BUSCAR GEN ===========================
elif modo == "🔍 Buscar Gen (NCBI)":
    st.subheader("Búsqueda clínica de genes en ClinVar (con variantes reales)")
    gen = st.text_input("Gen (ej. BTD, BRCA1, GAA, LDLR):", "BTD").strip().upper()

    if st.button("Buscar variantes del gen") and gen:
        # Ficha ACMG si existe
        if gen in ACMG_SF_GENES:
            i = ACMG_SF_GENES[gen]
            st.success(f"**{gen}** está en el panel ACMG SF v3.3 — {i['pathology']} ({i['inheritance']})")
            st.markdown(
                f"- **Coordenadas GRCh38:** chr{i['chr']}:{i['start']:,}-{i['end']:,}\n"
                f"- **Tratamiento/acción:** {i.get('treatment','N/A')}"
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
                # Estadísticas reales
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

# ============================== 12. VISOR IGV GLOBAL ==========================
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

# Si escriben un símbolo de gen del panel, resolver coordenadas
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
st.caption("Marcelo Zumarraga — Ecuador | NOVARCEL GENOMA v3.1 — BTD + ACMG SF v3.3")
