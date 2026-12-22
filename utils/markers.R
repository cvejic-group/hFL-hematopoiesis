## add more markers
blood_markers_more <- c(
  "CD34", "SPINK2", "MLLT3", "HLF", "MECOM", "RUNX1", "HOXA9",
  "CDK6", "SELL", "CD52", "PROM1", "MEIS1", "MYB", "ITGA6", # HSC/MPP
  "MPO", "AZU1", "SPI1", "LYZ", # Granulocyte
  "GATA1", "GATA2", "TESPA1", "KLF1", "CTNNB1", # MEMPs (megakaryocyte-erythroid-mast cell progenitor)
  "FAM178B", "BLVRB", "TFRC", "AHSP", "ALAS2", "HBA1", "HBB", "GYPA", "BPGM", # Erythroid
  "ITGA2B", "GP9", "PLEK", "MPL", "PECAM1", "CXCR4", "PPBP", "PF4", # Megakaryocytes
  "HDC", "CPA3", "LMO4", "CD63", "ENPP3", "TPSAB1", "TPSB2", # Mast cells
  "CD14", "FCGR3A", "FCN1", "S100A9", "CD68", "MNDA", # Monocytes
  "CD163", "MS4A7", "C1QA", "MRC1", "CTSB", "MARCO", "CD5L", "VCAM1", # Kupffer cells
  "CLEC9A", "THBD", "XCR1", "BATF3", # cDC1
  "CD1C", "CLEC4A", "CLEC10A", # cDC2
  "FLT3", "VCAN", # cDC3
  "ACY3", "IRF8", "CLEC4C", "IL3RA", "MPEG1", # pDCs
  "AXL", "SIGLEC6", # ASDC
  "IL7R", "JCHAIN", "LTB", "CD7", # LP
  "EBF1", "PAX5", "CD79A", "CD79B", "MME", "IGLL1", "IGHM", "IGHD",
  "CD19", "MS4A1", "IRF4", "DNTT", "RAG1", "RAG2", "CD24", "CD38", # B cells
  "CD5", "CD27", "SPN", "CCR10", # B1
  "IL2RB", "KLRD1", "KLRF1", "NCR1", "NCAM1", "PRF1", "GZMA", "GNLY", "NKG7", # NK
  "TCF7", "RORC", "AHR", "ID2", "NCR2", # ILC3
  "CD3D", "CD3E", "CD3G", "TRAC", "FOXP3", "TIGIT", "CD4", "CD8A", "CD8B", # T
  "KIT", "GATA3", "IL1A", "IL1B",
  "PTPRC", # CD45
  "ALB", "AFP", # Hepatocytes
  "CDH5", "KDR", # endothelial cells
  "STAB1", "STAB2", "LYVE1", "DCN", # LSECs
  "COL1A1", "COL3A1", "RBP1", # stellate cells
  "KRT19",
  "MKI67", "TOP2A" # cycling
)

# Mapping human haematopoietic stem cells from haemogenic endothelium to birth
Hanna_HSC_signature <- c("RUNX1", "HLF", "HOXA9", "MLLT3", "MECOM", "SPINK2")
# Fig. 2e
Hanna_HSC_TFs <- c(
  "RUNX1", "SPI1", "TAL1", "LYL1", "LMO2", "MYC", "ETV6", "BCL11A", "GFI1", "GFI1B",
  "GATA2", "GATA3", "MYB", "MLLT3", "HLF", "HOXA7", "HOXA9", "PBX1", "PRDM16", "MECOM"
)
