# 🧬 NOVARCEL GENOMA v2

**Herramienta ligera de pre-cribado y generación de reportes para hallazgos secundarios ACMG SF v3.3 orientada a laboratorios ecuatorianos/latinoamericanos.**

- **Escenario principal de validación:** Deficiencia de Biotinidasa (**BTD**, gen `chr3:15,601,340–15,722,311`, herencia autosómica recesiva, tratable con biotina oral, ausente del tamizaje metabólico neonatal de Ecuador).
- **Marco de reporte:** Reglas ACMG SF v3.3 (AD: 1 variante P/LP; AR: 1 homocigoto P/LP o 2 heterocigotos P/LP; XL: hemicigoto/homocigoto P/LP).
- **Enriquecimiento local Ecuador:** Capa de anotación para variantes recurrentes conocidas en `ATP7B` (Wilson), `NAGLU` (Sanfilippo B) y `GHR` (Laron).

## Funcionalidades

1. **Anonimización y trazabilidad:** lectura en streaming de `.vcf`, `.vcf.gz` y `.txt`; conserva columnas 1–8 + `GT` y calcula hash `SHA-256`.
2. **Filtrado por genes ACMG SF v3.3:** incluye 18 genes de las categorías principales (metabolismo, cardiovascular, cáncer hereditario) + genes de enriquecimiento local.
3. **Filtro de frecuencia alélica:** descarta variantes con `INFO/AF > 0.05` (5%).
4. **Consulta ClinVar:** anotación automática vía NCBI E-utilities.
5. **Lógica de reporte ACMG SF:** diferencia entre *Hallazgo secundario reportable* y *Portador*.
6. **Reporte PDF trazable:** fecha en zona horaria de Ecuador (`America/Guayaquil`), hash SHA-256, sección BTD, otros reportables y portadores.
7. **Visor genómico IGV.js** integrado (locus BTD por defecto en GRCh38).

## Limitaciones conocidas

- Herramienta de pre-cribado / prueba de concepto en validación; **no sustituye el diagnóstico médico profesional**.
- No detecta variantes estructurales ni heterocigotos compuestos por fase.
- Depende de consultas en vivo a ClinVar sin versión congelada.

## Ejecución local

```bash
pip install -r requirements.txt
streamlit run GENOMA.py
