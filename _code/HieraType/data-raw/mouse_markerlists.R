


markerslist_mouse_immune <- HieraType::make_markerslist(
  
  index_marker = list(
    tcell = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd247",
      "Trbc1", "Trbc2"
    ),
    
    bcell = c(
      "Cd19", "Ms4a1", "Cd79a", "Cd79b"
    ),
    
    monocyte = c(
      "Ly6c2", "Ccr2", "Lyz2", "Ctss"
    ),
    
    macrophage = c(
      "Adgre1", "Csf1r", "Cd68",
      "C1qa", "Mertk"
    ),
    
    dendritic = c(
      "Flt3", "Zbtb46", "Itgax", "Clec9a", "Xcr1"
    ),
    
    mast = c(
      "Kit", "Cpa3", "Ms4a2",
      "Mcpt4", "Mcpt6"
    ),
    
    neutrophil = c(
      "Ly6g", "Csf3r", "Mpo",
      "S100a8", "S100a9"
    ),
    
    nk = c(
      "Ncr1", "Klrd1", "Klrk1",
      "Klrb1c"
    )
  ),
  
  predictors = list(
    
    tcell = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd247",
      "Cd2", "Trbc1", "Trbc2",
      "Lck", "Lat", "Itk", "Trat1",
      "Cd4", "Cd8a", "Cd8b1",
      "Il7r", "Cd27", "Cd28",
      "Sell", "Ccr7",
      "Tcf7", "Lef1", "Bach2", "Klf2",
      "Themis", "Satb1",
      "Runx1", "Runx3",
      "Stat3", "Stat4", "Stat5a", "Stat5b",
      "Icos", "Cd40lg",
      "Tbx21", "Gata3", "Rorc", "Foxp3",
      "Il2ra", "Ctla4",
      "Pdcd1", "Lag3", "Tigit", "Havcr2",
      "Tox",
      "Gzmk", "Gzma", "Gzmb",
      "Prf1", "Nkg7",
      "Ccl5", "Ifng", "Tnf",
      "Cxcr3", "Cxcr6", "Cx3cr1",
      "Klrg1",
      "Cd44", "Cd69",
      "Fasl",
      "Il2", "Il4", "Il5", "Il13",
      "Il17a", "Il17f", "Il10",
      "Ccr6", "Cxcr5",
      "Tnfrsf18", "Tnfrsf4", "Tnfrsf9",
      "Entpd1",
      "Trdc", "Trgc1", "Trgc2",
      "Zbtb16", "Id2",
      "Eomes", "Prdm1",
      "Bcl6", "Nr4a2"
    ),
    
    bcell = c(
      "Cd19", "Ms4a1", "Cd79a", "Cd79b",
      "Cd37", "Cd22",
      "Pax5", "Ebf1", "Spi1", "Spib",
      "Blnk", "Blk", "Bank1",
      "Cd74", "H2-Aa", "H2-Ab1", "H2-Eb1",
      "Cd40", "Cd72", "Cd83", "Cd86",
      "Cd180",
      "Cr2", "Fcer2a",
      "Tnfrsf13b", "Tnfrsf13c",
      "Fcmr",
      "Cxcr5",
      "Ighm", "Ighd",
      "Cd24a", "Cd38",
      "Cd69",
      "Cd80",
      "Fcgr2b",
      "Aicda",
      "Bach2", "Bcl6",
      "Irf4", "Irf8",
      "Prdm1",
      "Mzb1", "Jchain", "Xbp1",
      "Sdc1", "Tnfrsf17",
      "Rag1", "Rag2",
      "Ly6d",
      "Ikzf1",
      "Stat3", "Stat6"
    ),
    
    monocyte = c(
      "Ly6c2", "Ccr2", "Lyz2",
      "Ctss", "Lsp1", "Lst1",
      "Tyrobp", "Aif1",
      "Fcgr1", "Fcgr3",
      "Csf1r",
      "Itgam", "Itgb2",
      "Sell",
      "S100a8", "S100a9",
      "Il1b",
      "Clec12a",
      "Ms4a6c",
      "Fpr1", "Fpr2",
      "Tlr2", "Tlr4",
      "Nlrp3",
      "Cd14",
      "Cd36",
      "Cst3",
      "Ctsb",
      "Lgals3",
      "Ccr5",
      "Cx3cr1",
      "Nr4a1",
      "Fcgr4",
      "Cd300a",
      "Trem1",
      "Cybb",
      "Hck",
      "Mafb",
      "Irf5",
      "Tnfaip3",
      "Il1rn",
      "Ccl2", "Ccl3", "Ccl4", "Ccl7",
      "Tnf",
      "Ifitm3"
    ),
    
    macrophage = c(
      "Adgre1", "Csf1r", "Cd68",
      "Mertk",
      "C1qa", "C1qb", "C1qc",
      "Aif1", "Tyrobp",
      "Lyz2", "Ctss",
      "Fcgr1",
      "Itgam",
      "Sirpa",
      "Msr1",
      "Mrc1",
      "Cd163",
      "Marco",
      "Folr2",
      "Lyve1",
      "Stab1",
      "Siglec1",
      "Trem2",
      "Apoe",
      "Gpnmb",
      "Spp1",
      "Lgals3",
      "Cst3",
      "Ctsb",
      "Lgmn",
      "F13a1",
      "Dab2",
      "Gas6",
      "Pltp",
      "Clec7a",
      "Cd36",
      "Fabp4",
      "Nos2",
      "Arg1",
      "Retnla",
      "Chil3",
      "Il10",
      "Il1b",
      "Tnf",
      "Tgfb1",
      "Cxcl9", "Cxcl10",
      "Ccl2", "Ccl3", "Ccl4",
      "Stat1", "Stat6",
      "Irf4", "Irf5",
      "Klf4",
      "Nr1h3",
      "Mmp9", "Mmp12"
    ),
    
    dendritic = c(
      "Flt3", "Zbtb46", "Itgax",
      "H2-Aa", "H2-Ab1", "H2-Eb1",
      "Cd74",
      "Cd80", "Cd86", "Cd40",
      "Cd83",
      "Ccr7",
      "Irf4", "Irf8",
      "Batf3",
      "Id2",
      "Clec9a", "Xcr1",
      "Cd24a",
      "Cadm1",
      "Sirpa",
      "Clec10a",
      "Cd209a",
      "Itgam",
      "Fcer1a",
      "Ccr2",
      "Cx3cr1",
      "Tlr3", "Tlr7", "Tlr9",
      "Il12b",
      "Il15",
      "Relb",
      "Ly75",
      "Csf2ra", "Csf2rb",
      "Ifnar1", "Ifnar2",
      "Stat1", "Stat2"
    ),
    
    mast = c(
      "Kit", "Cpa3",
      "Ms4a2", "Fcer1a",
      "Mcpt4", "Mcpt5", "Mcpt6",
      "Tpsb2",
      "Cma1",
      "Hdc",
      "Gata2",
      "Gata1",
      "Il1rl1",
      "Hpgds",
      "Ltc4s",
      "Fcer1g",
      "Syk", "Lyn",
      "Cd63",
      "Cd9",
      "Il4", "Il13",
      "Il6", "Il10",
      "Tnf",
      "Ccl2", "Ccl3", "Ccl4",
      "Ccl5",
      "Ptgs2",
      "Rab27a",
      "Vamp8",
      "Unc13d"
    ),
    
    neutrophil = c(
      "Ly6g",
      "Csf3r",
      "Mpo",
      "S100a8", "S100a9",
      "Elane", "Prtn3",
      "Ctsg",
      "Ltf",
      "Camp",
      "Ngp",
      "Retnlg",
      "Lcn2",
      "Pglyrp1",
      "Slpi",
      "Mmp8", "Mmp9",
      "Cxcr2",
      "Fpr1",
      "Itgam",
      "Fcgr3",
      "Fcgr4",
      "Sell",
      "Ceacam1",
      "Il1b",
      "Nlrp3",
      "Tlr2", "Tlr4",
      "Cybb", "Cyba",
      "Ncf1", "Ncf2", "Ncf4",
      "Gfi1",
      "Cebpe", "Cebpb",
      "Srgn"
    ),
    
    nk = c(
      "Ncr1",
      "Klrd1",
      "Klrk1",
      "Klrb1c",
      "Klrc1", "Klrc2",
      "Klrg1",
      "Nkg7",
      "Prf1",
      "Gzmb", "Gzma",
      "Ccl5",
      "Ifng",
      "Tnf",
      "Eomes",
      "Tbx21",
      "Zeb2",
      "Id2",
      "Tyrobp",
      "Fcer1g",
      "Cd244a",
      "Cd160",
      "Il2rb",
      "Il18r1",
      "Cx3cr1",
      "Cxcr6",
      "Cd69",
      "Tigit",
      "Sell"
    )
  )
)
usethis::use_data(markerslist_mouse_immune, overwrite = TRUE)


markerslist_mouse_tcellmajor <- HieraType::make_markerslist(
  
  index_marker = list(
    
    cd8t = c(
      "Cd8a", "Cd8b1"
    ),
    
    cd4t = c(
      "Cd4"
    )
  ),
  
  predictors = list(
    
    cd8t = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Cd247",
      "Trbc1", "Trbc2",
      "Il7r",
      "Cd27", "Cd28",
      "Sell", "Ccr7",
      "Tcf7", "Lef1",
      "Foxp1", "Bach2", "Klf2",
      "Themis",
      "Runx3",
      "Batf",
      "Eomes", "Tbx21", "Prdm1",
      "Pdcd1", "Lag3", "Tigit", "Havcr2",
      "Tox",
      "Gzmk", "Gzma", "Gzmb",
      "Prf1",
      "Nkg7",
      "Klrg1", "Klrd1",
      "Ifng", "Tnf",
      "Ccl5",
      "Cxcr3", "Cx3cr1",
      "Fas", "Fasl",
      "Cd44", "Cd69"
    ),
    
    cd4t = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd4",
      "Cd247",
      "Trbc1", "Trbc2",
      "Il7r",
      "Cd27", "Cd28",
      "Sell", "Ccr7",
      "Tcf7", "Lef1",
      "Foxp1", "Bach2", "Klf2",
      "Themis",
      "Icos",
      "Cd40lg",
      "Runx1",
      "Gata3", "Tbx21", "Rorc",
      "Foxp3", "Il2ra", "Ctla4",
      "Pdcd1", "Lag3", "Tigit", "Havcr2",
      "Il2", "Ifng",
      "Il4", "Il5", "Il13",
      "Il17a", "Il17f",
      "Il10",
      "Ccr6", "Cxcr5",
      "Prdm1", "Bcl6",
      "Tox",
      "Cd44", "Cd69"
    )
  )
)
usethis::use_data(markerslist_mouse_tcellmajor, overwrite = TRUE)

markerslist_mouse_cd4tminor <- HieraType::make_markerslist(
  
  index_marker = list(
    
    cd4_naive = c(
      "Tcf7", "Lef1", "Sell", "Ccr7"
    ),
    
    cd4_tem = c(
      "Cd44", "Cxcr3", "Il7r", "Ccr6"
    ),
    
    cd4_tcm = c(
      "Ccr7", "Il7r", "Sell", "Tcf7"
    ),
    
    cd4_th1 = c(
      "Tbx21", "Ifng", "Cxcr3", "Il12rb2", "Stat4"
    ),
    
    cd4_th2 = c(
      "Gata3", "Il4", "Il5", "Il13"
    ),
    
    cd4_th17 = c(
      "Rorc", "Il17a", "Il17f", "Il23r"
    ),
    
    cd4_treg = c(
      "Foxp3", "Il2ra", "Ctla4", "Tnfrsf18"
    )
  ),
  
  predictors = list(
    
    cd4_naive = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Tcf7", "Lef1",
      "Sell", "Ccr7", "Il7r",
      "Cd27", "Cd28",
      "Bach2", "Klf2",
      "Foxp1",
      "Satb1",
      "Themis",
      "Rasgrp1",
      "Gimap4", "Gimap5", "Gimap6",
      "Ltb",
      "Mal",
      "Txk"
    ),
    
    cd4_tem = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Cd44",
      "Il7r",
      "Cxcr3",
      "Ccr6",
      "Gzmk", "Gzma",
      "Ccl5",
      "Ifng", "Tnf",
      "Icos",
      "Pdcd1",
      "Lag3",
      "Cd69",
      "Prdm1",
      "Tbx21",
      "Eomes",
      "Runx3",
      "Batf",
      "Rora",
      "Cxcr5",
      "Nkg7"
    ),
    
    cd4_tcm = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Ccr7", "Il7r", "Sell",
      "Tcf7", "Lef1",
      "Cd27", "Cd28",
      "Bach2",
      "Klf2",
      "Foxp1",
      "Satb1",
      "Rasgrp1",
      "Gimap4",
      "Ltb",
      "Bcl2",
      "Tnfrsf4",
      "Icos"
    ),
    
    cd4_th1 = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Tbx21",
      "Ifng",
      "Cxcr3",
      "Stat4",
      "Il12rb2",
      "Il18r1",
      "Ccr5",
      "Cd40lg",
      "Il2",
      "Tnf",
      "Gzmk",
      "Ccl5",
      "Runx3",
      "Prdm1",
      "Bcl6",
      "Icos",
      "Cd69"
    ),
    
    cd4_th2 = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Gata3",
      "Il4", "Il5", "Il13",
      "Ccr4",
      "Il1rl1",
      "Stat6",
      "Il4ra",
      "Icos",
      "Cd40lg",
      "Irf4",
      "Batf",
      "Il9",
      "Prdm1",
      "Klf4",
      "Rora"
    ),
    
    cd4_th17 = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Rorc",
      "Il17a", "Il17f",
      "Il23r",
      "Ccr6",
      "Il22",
      "Ccl20",
      "Stat3",
      "Batf",
      "Ahr",
      "Rora",
      "Irf4",
      "Il21",
      "Cd69",
      "Icos",
      "Tnfsf11"
    ),
    
    cd4_treg = c(
      "Cd3d", "Cd3e", "Cd3g", "Cd4",
      "Foxp3",
      "Il2ra",
      "Ctla4",
      "Tnfrsf18",
      "Icos",
      "Tigit",
      "Lag3",
      "Ccr8",
      "Ccr4",
      "Il10",
      "Ebi3",
      "Tnfrsf4",
      "Tnfrsf9",
      "Entpd1",
      "Lrrc32",
      "Batf",
      "Prdm1",
      "Ikzf2",
      "Cd69",
      "Stat5a", "Stat5b"
    )
  )
)
usethis::use_data(markerslist_mouse_cd4tminor, overwrite = TRUE)


markerslist_mouse_cd8tminor <- HieraType::make_markerslist(
  
  index_marker = list(
    
    cd8_naive = c(
      "Tcf7", "Lef1", "Ccr7", "Sell", "Il7r"
    ),
    
    cd8_tem = c(
      "Gzmk", "Gzma", "Cxcr3", "Cd69", "Il7r"
    ),
    
    cd8_tcm = c(
      "Ccr7", "Il7r", "Sell", "Tcf7"
    ),
    
    cd8_cytotoxic = c(
      "Gzmb", "Prf1", "Nkg7", "Klrd1", "Ifng"
    ),
    
    cd8_exhausted = c(
      "Pdcd1", "Lag3", "Tigit", "Havcr2", "Tox"
    )
  ),
  
  predictors = list(
    
    cd8_naive = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Tcf7", "Lef1",
      "Ccr7", "Sell", "Il7r",
      "Cd27", "Cd28",
      "Bach2", "Klf2",
      "Ltb",
      "Themis",
      "Foxp1",
      "Rasgrp1",
      "Satb1",
      "Bcl2"
    ),
    
    cd8_tem = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Cd44",
      "Gzmk", "Gzma",
      "Cxcr3",
      "Cd69",
      "Il7r",
      "Prf1",
      "Ifng", "Tnf",
      "Ccl5",
      "Cx3cr1",
      "Icos",
      "Pdcd1",
      "Lag3",
      "Stat4",
      "Eomes"
    ),
    
    cd8_tcm = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Ccr7", "Il7r", "Sell",
      "Tcf7", "Lef1",
      "Cd27", "Cd28",
      "Bach2",
      "Foxp1",
      "Klf2",
      "Runx3",
      "Bcl2",
      "Gzmk",
      "Cxcr3"
    ),
    
    cd8_cytotoxic = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Gzmb", "Gzma",
      "Prf1",
      "Nkg7",
      "Klrd1",
      "Klrg1",
      "Klrk1",
      "Ifng",
      "Ccl5",
      "Cx3cr1",
      "Fasl",
      "Tbx21",
      "Eomes",
      "Runx3",
      "Zeb2",
      "Id2"
    ),
    
    cd8_exhausted = c(
      "Cd3d", "Cd3e", "Cd3g",
      "Cd8a", "Cd8b1",
      "Pdcd1",
      "Lag3",
      "Tigit",
      "Havcr2",
      "Tox",
      "Entpd1",
      "Ctla4",
      "Batf",
      "Irf4",
      "Runx3",
      "Nr4a1", "Nr4a2", "Nr4a3",
      "Eomes",
      "Tbx21",
      "Cxcl13",
      "Cd69"
    )
  )
)
usethis::use_data(markerslist_mouse_cd8tminor, overwrite = TRUE)



markerslist_mouse_l1 <- HieraType::make_markerslist(
  
  index_marker = list(
    
    epithelial = c(
      "Epcam",
      "Krt8",
      "Krt18",
      "Cdh1"
    ),
    
    endothelial = c(
      "Pecam1",
      "Cdh5",
      "Kdr",
      "Emcn"
    ),
    
    fibroblast = c(
      "Col1a1",
      "Col1a2",
      "Dcn",
      "Pdgfra"
    ),
    
    plasma = c(
      "Jchain",
      "Mzb1",
      "Sdc1",
      "Tnfrsf17",
      "Prdm1"
    ),
    
    immune = c(
      "Ptprc",
      "Itgb2",
      "Spi1",
      "Cd52",
      "Coro1a"
    ),
    
    smooth_muscle = c(
      "Myh11",
      "Acta2",
      "Tagln",
      "Cnn1"
    )
  ),
  
  predictors = list(
    
    epithelial = c(
      "Epcam",
      "Cdh1",
      "Krt8", "Krt18", "Krt19",
      "Krt7",
      "Krt5", "Krt14",
      "Krt4", "Krt13",
      "Krt15", "Krt17",
      "Cldn1", "Cldn3", "Cldn4",
      "Cldn7", "Cldn10", "Cldn18",
      "Ocln",
      "Tjp1", "Tjp2", "Tjp3",
      "Dsp",
      "Dsg2",
      "Jup",
      "Itga6", "Itgb4",
      "Cd24a",
      "Tacstd2",
      "Muc1", "Muc13",
      "Anxa1", "Anxa2", "Anxa3", "Anxa4",
      "S100a10", "S100a11", "S100a14",
      "Sfn",
      "Spint1",
      "Slpi",
      "Csta",
      "Fxyd3",
      "Esrp1", "Esrp2",
      "Foxa1", "Foxa2",
      "Gata4", "Gata6",
      "Sox9",
      "Hnf4a",
      "Klf4",
      "Prom1",
      "Agr2",
      "Cftr",
      "Alcam"
    ),
    
    endothelial = c(
      "Pecam1",
      "Cdh5",
      "Vwf",
      "Kdr",
      "Flt1",
      "Tek",
      "Tie1",
      "Esam",
      "Emcn",
      "Cldn5",
      "Eng",
      "Ecscr",
      "Ptprb",
      "Egfl7",
      "Erg",
      "Fli1",
      "Cd34",
      "Cd93",
      "Icam2",
      "Plvap",
      "Esm1",
      "Robo4",
      "Ramp2",
      "Adgrl4",
      "Adgrf5",
      "Cav1",
      "Cav2",
      "Nos3",
      "Epas1",
      "Procr",
      "Thbd",
      "Tfpi",
      "S1pr1",
      "Gja5",
      "Gja4",
      "Efnb2",
      "Ephb4",
      "Apln",
      "Aplnr",
      "Ackr1",
      "Lyve1",
      "Flt4",
      "Prox1",
      "Col4a1", "Col4a2",
      "Lama4",
      "Sparcl1",
      "Rgcc"
    ),
    
    fibroblast = c(
      "Col1a1", "Col1a2",
      "Col3a1",
      "Col5a1", "Col5a2",
      "Col6a1", "Col6a2", "Col6a3",
      "Dcn",
      "Lum",
      "Pdgfra",
      "Dpt",
      "Col14a1",
      "Col15a1",
      "Fn1",
      "Sparc",
      "Vim",
      "Thy1",
      "Cd34",
      "Pdpn",
      "Ddr2",
      "Fbln1", "Fbln2", "Fbln5",
      "Mfap4", "Mfap5",
      "Lox", "Loxl1",
      "Mmp2",
      "Timp1", "Timp2", "Timp3",
      "Ccn2",
      "Cxcl12",
      "Cxcl14",
      "Igfbp5", "Igfbp6",
      "Tgfbi",
      "Grem1",
      "Wnt2",
      "Wnt5a",
      "Rspo3",
      "Prrx1",
      "Prrx2",
      "Meox1",
      "Fap",
      "Postn",
      "Cdh11",
      "Tnc",
      "Adamts2",
      "Adamts5"
    ),
    
    plasma = c(
      "Jchain",
      "Mzb1",
      "Prdm1",
      "Xbp1",
      "Irf4",
      "Sdc1",
      "Tnfrsf17",
      "Derl3",
      "Fkbp11",
      "Hspa5",
      "Hsp90b1",
      "Sec61a1",
      "Sec61b",
      "Ssr4",
      "Manf",
      "Pdia4",
      "Ppib",
      "Creld2",
      "Herpud1",
      "Edem1",
      "Ell2",
      "Igkc",
      "Iglc1",
      "Ighm",
      "Igha"
    ),
    
    immune = c(
      "Ptprc",
      "Itgb2",
      "Spi1",
      "Coro1a",
      "Cd52",
      "Lsp1",
      "Tyrobp",
      "Fcer1g",
      "Lcp1",
      "Cd3d", "Cd3e", "Cd3g",
      "Cd247",
      "Cd4",
      "Cd8a", "Cd8b1",
      "Trbc1", "Trbc2",
      "Cd19",
      "Cd79a", "Cd79b",
      "Ms4a1",
      "Cd22",
      "Ncr1",
      "Klrd1",
      "Klrk1",
      "Nkg7",
      "Lyz2",
      "Csf1r",
      "Fcgr1",
      "Fcgr3",
      "Itgam",
      "Itgax",
      "Aif1",
      "Ctss",
      "Cst3",
      "C1qa", "C1qb", "C1qc",
      "Adgre1",
      "Cd68",
      "Mertk",
      "Ly6c2",
      "Ccr2",
      "Ly6g",
      "Csf3r",
      "Mpo",
      "S100a8", "S100a9",
      "Kit",
      "Cpa3",
      "Ms4a2",
      "Fcer1a",
      "H2-Aa",
      "H2-Ab1",
      "Cd74",
      "Flt3"
    ),
    
    smooth_muscle = c(
      "Myh11",
      "Acta2",
      "Tagln",
      "Cnn1",
      "Myl9",
      "Mylk",
      "Myocd",
      "Lmod1",
      "Synpo2",
      "Des",
      "Smtn",
      "Actg2",
      "Tpm1", "Tpm2",
      "Cald1",
      "Pde5a",
      "Gucy1a1",
      "Gucy1b1",
      "Kcnmb1",
      "Kcnma1",
      "Notch3",
      "Rgs5",
      "Pdgfrb",
      "Cspg4",
      "Abcc9",
      "Kcnj8",
      "Ednra",
      "Itga7"
    )
  )
)

usethis::use_data(markerslist_mouse_l1, overwrite = TRUE)

pipeline_mouse_io <- HieraType::make_pipeline(
  
  markerslists = list(
    "l1"             = markerslist_mouse_l1,
    "immune"         = markerslist_mouse_immune,
    "tmajor"         = markerslist_mouse_tcellmajor,
    "cd4minor"       = markerslist_mouse_cd4tminor,
    "cd8minor"       = markerslist_mouse_cd8tminor
  ),
  
  priors = list(
    "immune"        = "l1",
    "tmajor"        = "immune",
    "cd4minor"      = "tmajor",
    "cd8minor"      = "tmajor"
  ),
  
  priors_category = list(
    "immune"        = "immune",
    "tmajor"        = "tcell",
    "cd4minor"      = "cd4t",
    "cd8minor"      = "cd8t"
  )
)
usethis::use_data(pipeline_mouse_io, overwrite = TRUE)

