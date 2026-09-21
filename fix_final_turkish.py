#!/usr/bin/env python3
"""Final cleanup of remaining Turkish characters in R scripts"""

FIXES = {
    "R/05_pcd_intersection_gsva.R": [
        ("# --- 1. Probe ID -> Gen Sembolü dönüşümü ---", "# --- 1. Probe ID -> Gene Symbol conversion ---"),
        ("# Probe -> Sembol haritası", "# Probe -> Symbol mapping"),
        ("# Boş symbolleri temizle", "# Clean empty symbols"),
        ("# Sembolü olanları filtrele", "# Filter those with symbols"),
        ("# Sembollü DEG tablolarını kaydet", "# Save symbol-annotated DEG tables"),
        ("# --- 5. GSVA için matrisi hazırla ---", "# --- 5. Prepare matrix for GSVA ---"),
        ("# Probe ID'leri symbole çevir", "# Convert probe IDs to symbols"),
        ("# Aynı symbol için birden fazla probe varsa max'ı al", "# If multiple probes per symbol, take max"),
        ("# PCD gen setini GSVA formatına cevir", "# Convert PCD gene set to GSVA format"),
        ("# --- 6. GSVA skorlaması ---", "# --- 6. GSVA scoring ---"),
    ],
    "R/08_machine_learning.R": [
        ("# ÖNEMLİ: type belirtme, tüm sütunları al", "# IMPORTANT: do not specify type, take all columns"),
        ("cat(\"Kullanılan sütun:\", gini_col, \"\\n\")", "cat(\"Used column:\", gini_col, \"\\n\")"),
        ("# --- 10. MAKALE GEN DOĞRULAMASI ---", "# --- 10. PAPER GENE VALIDATION ---"),
    ],
    "R/10_correlation_gsea.R": [
        ("cat(\"   Yetersiz gen, atlanıyor.\\n\")", "cat(\"   Insufficient genes, skipping.\\n\")"),
    ],
    "R/12_immunofluorescence.R": [
        ("# Immünofloresan goruntu analizi (experimentsel dogrulama simulasyonu)", 
         "# Immunofluorescence image analysis (experimental validation simulation)"),
        ("cat(\"\\nNOT: Real immünofloresan images for lab experimenti is required.\\n\")", 
         "cat(\"\\nNOTE: Real immunofluorescence images require a lab experiment.\\n\")"),
    ],
}

for filepath, fixes in FIXES.items():
    with open(filepath, "r", encoding="utf-8") as f:
        content = f.read()
    
    changes = 0
    for tr, en in fixes:
        if tr in content:
            content = content.replace(tr, en)
            changes += 1
        else:
            print(f"⚠️  Not found in {filepath}: {tr[:50]}...")
    
    with open(filepath, "w", encoding="utf-8") as f:
        f.write(content)
    
    print(f"✅ {filepath}: {changes}/{len(fixes)} replacements")

print("\n🎯 Final cleanup complete!")
