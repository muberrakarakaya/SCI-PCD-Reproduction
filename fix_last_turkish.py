#!/usr/bin/env python3
"""Fix last remaining Turkish words in R scripts"""

FIXES = {
    "R/04_deg_analysis.R": [
        ("# Bulk RNA-seq DEG analizi: ComBat + limma",
         "# Bulk RNA-seq DEG analysis: ComBat + limma"),
    ],
    "R/14_improved_figures.R": [
        ('cat("  -> Fig10_Correlation_Heatmap_v2.png (gen isimleri ile)\\n")',
         'cat("  -> Fig10_Correlation_Heatmap_v2.png (with gene names)\\n")'),
        ('cat("  -> Fig10b_Focus_Correlation.png (5 gen + korele)\\n")',
         'cat("  -> Fig10b_Focus_Correlation.png (5 genes + correlated)\\n")'),
        ('cat("  -> Fig8A_LassoCV_v2.png (duzeltilmis)\\n")',
         'cat("  -> Fig8A_LassoCV_v2.png (improved)\\n")'),
        ('cat("  -> Fig8A_LassoCoef.png (yeni)\\n")',
         'cat("  -> Fig8A_LassoCoef.png (new)\\n")'),
        ('cat("  -> Fig8B_RF_Importance_v2.png (tum genler)\\n")',
         'cat("  -> Fig8B_RF_Importance_v2.png (all genes)\\n")'),
        ('cat("  -> Fig5_Venn_v2.png (profesyonel)\\n")',
         'cat("  -> Fig5_Venn_v2.png (professional)\\n")'),
        ('cat("  -> Fig8C_Venn_v2.png (profesyonel)\\n")',
         'cat("  -> Fig8C_Venn_v2.png (professional)\\n")'),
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
            print(f"⚠️  Not found: {tr[:60]}...")
    
    with open(filepath, "w", encoding="utf-8") as f:
        f.write(content)
    
    print(f"✅ {filepath}: {changes}/{len(fixes)} replacements")

print("\n🎯 Done!")
